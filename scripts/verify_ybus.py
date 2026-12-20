#!/usr/bin/env python3
"""Standalone complex-Ybus AC-OPF verifier and table reproducer for ACTIVSg10k State 1137.

Reads ONLY standard MATPOWER .m case files, compressed 15-digit solution JSONs,
and reference CSV/JSON artifacts inside this reproducibility package.
Zero external solver dependencies beyond NumPy and SciPy.
"""
import csv
import gzip
import json
import math
import re
from collections import Counter
from pathlib import Path

import numpy as np
import scipy.sparse as sp


ROOT = Path(__file__).resolve().parent.parent


def parse_matpower_m(path: Path) -> dict:
    """Minimal self-contained parser for standard MATPOWER v2 .m files."""
    text = path.read_text()
    m_base = re.search(r"mpc\.baseMVA\s*=\s*([0-9eE.+\-]+)\s*;", text)
    base_mva = float(m_base.group(1))

    def parse_matrix(name: str) -> np.ndarray:
        m = re.search(rf"mpc\.{name}\s*=\s*\[(.*?)\];", text, re.S)
        if not m:
            raise ValueError(f"Missing mpc.{name} in {path}")
        rows = []
        for raw_line in m.group(1).splitlines():
            line = raw_line.split("%")[0].strip().rstrip(";").strip()
            if not line:
                continue
            rows.append([float(x) for x in line.split()])
        return np.array(rows, dtype=np.float64)

    return {
        "baseMVA": base_mva,
        "bus": parse_matrix("bus"),
        "gen": parse_matrix("gen"),
        "branch": parse_matrix("branch"),
        "gencost": parse_matrix("gencost"),
    }


def build_ybus(mpc: dict):
    """Build exact complex pi-model Ybus and per-branch admittance tuples."""
    bus = mpc["bus"]
    branch = mpc["branch"]
    base_mva = mpc["baseMVA"]
    nb = bus.shape[0]

    rows, cols, vals = [], [], []
    br_params = []
    for k in range(branch.shape[0]):
        status = branch[k, 10]
        if status <= 0.0:
            br_params.append(None)
            continue
        f = int(round(branch[k, 0])) - 1
        t = int(round(branch[k, 1])) - 1
        r = float(branch[k, 2])
        x = float(branch[k, 3])
        bch = float(branch[k, 4])
        rate_a = float(branch[k, 5])
        tap = float(branch[k, 8])
        if tap <= 0.0:
            tap = 1.0
        shift = math.radians(float(branch[k, 9]))
        ys = 1.0 / complex(r, x)
        a = tap * complex(math.cos(shift), math.sin(shift))
        yff = (ys + 1j * 0.5 * bch) / (tap * tap)
        yft = -ys / a.conjugate()
        ytf = -ys / a
        ytt = ys + 1j * 0.5 * bch
        br_params.append((f, t, yff, yft, ytf, ytt, rate_a))
        rows.extend([f, f, t, t])
        cols.extend([f, t, f, t])
        vals.extend([yff, yft, ytf, ytt])

    # Bus shunts
    gs_pu = bus[:, 4] / base_mva
    bs_pu = bus[:, 5] / base_mva
    for i in range(nb):
        if gs_pu[i] != 0.0 or bs_pu[i] != 0.0:
            rows.append(i)
            cols.append(i)
            vals.append(complex(gs_pu[i], bs_pu[i]))

    Ybus = sp.csc_matrix((vals, (rows, cols)), shape=(nb, nb))
    return Ybus, br_params


def _require_finite(arr, name: str) -> np.ndarray:
    a = np.asarray(arr, dtype=np.float64)
    if not np.all(np.isfinite(a)):
        bad = int(np.size(a) - np.count_nonzero(np.isfinite(a)))
        raise ValueError(f"Non-finite values ({bad}) detected in solution field '{name}'")
    return a


def verify_solution(mpc: dict, sol: dict, n_real_gen: int = 2485) -> dict:
    """Verify full nonlinear AC KCL, bounds, MVA limits, and quadratic fuel cost."""
    bus = mpc["bus"]
    gen = mpc["gen"][:n_real_gen]
    gencost = mpc["gencost"][:n_real_gen]
    base_mva = mpc["baseMVA"]
    nb = bus.shape[0]

    vm = _require_finite(sol["vm_pu"], "vm_pu")
    va = np.deg2rad(_require_finite(sol["va_deg"], "va_deg"))
    if vm.shape != (nb,) or va.shape != (nb,):
        raise ValueError(f"Expected voltage arrays of shape ({nb},), got {vm.shape} / {va.shape}")
    V = vm * np.exp(1j * va)

    Ybus, br_params = build_ybus(mpc)
    S_calc_mva = V * np.conj(Ybus @ V) * base_mva

    # Real generation injection & bounds
    pg = _require_finite(sol["pg_mw"], "pg_mw")[:n_real_gen]
    qg = _require_finite(sol["qg_mvar"], "qg_mvar")[:n_real_gen]
    if pg.shape != (n_real_gen,) or qg.shape != (n_real_gen,):
        raise ValueError(f"Expected generator arrays of length >= {n_real_gen}, got {pg.shape} / {qg.shape}")
    P_gen = np.zeros(nb, dtype=np.float64)
    Q_gen = np.zeros(nb, dtype=np.float64)
    max_pg_viol = 0.0
    max_qg_viol = 0.0
    fuel_cost = 0.0
    for k in range(n_real_gen):
        if gen[k, 7] <= 0.0:
            max_pg_viol = max(max_pg_viol, abs(float(pg[k])))
            max_qg_viol = max(max_qg_viol, abs(float(qg[k])))
            continue
        b = int(round(gen[k, 0])) - 1
        P_gen[b] += pg[k]
        Q_gen[b] += qg[k]
        pmax, pmin = float(gen[k, 8]), float(gen[k, 9])
        qmax, qmin = float(gen[k, 3]), float(gen[k, 4])
        max_pg_viol = max(max_pg_viol, pmin - float(pg[k]), float(pg[k]) - pmax)
        max_qg_viol = max(max_qg_viol, qmin - float(qg[k]), float(qg[k]) - qmax)
        c2, c1, c0 = float(gencost[k, 4]), float(gencost[k, 5]), float(gencost[k, 6])
        fuel_cost += c2 * float(pg[k]) * float(pg[k]) + c1 * float(pg[k]) + c0

    # Net load after constant-PF native + unity-PF campus shedding
    pd_tot = bus[:, 2].copy()
    qd_tot = bus[:, 3].copy()
    sn = _require_finite(sol["shed_nat_mw"], "shed_nat_mw")
    sc = _require_finite(sol["shed_dc_mw"], "shed_dc_mw")
    if sn.shape != (nb,) or sc.shape != (nb,):
        raise ValueError(f"Expected shedding arrays of shape ({nb},), got {sn.shape} / {sc.shape}")

    # Recover native Pd (subtract 500 MW campus from campus bus if present)
    pd_nat = pd_tot.copy()
    c_bus1 = sol["campus_bus_i_1based"]
    c_mw = float(sol["campus_mw"])
    if c_bus1 is not None and c_mw > 0.0:
        pd_nat[c_bus1 - 1] -= c_mw

    # Constant-PF reactive shedding on native load (campus is unity PF)
    qn_shed = np.where(pd_nat > 1e-12, sn * (qd_tot / np.where(pd_nat > 1e-12, pd_nat, 1.0)), 0.0)
    P_mis = S_calc_mva.real - P_gen + (pd_tot - sn - sc)
    Q_mis = S_calc_mva.imag - Q_gen + (qd_tot - qn_shed)

    max_p_mis = float(np.max(np.abs(P_mis)))
    max_q_mis = float(np.max(np.abs(Q_mis)))

    # Voltage limits
    vmax, vmin = bus[:, 11], bus[:, 12]
    max_v_viol = float(max(0.0, np.max(vmin - vm), np.max(vm - vmax)))

    # Shedding bounds
    max_shed_viol = float(max(0.0, np.max(-sn), np.max(sn - pd_nat), np.max(-sc)))
    if c_bus1 is not None:
        max_shed_viol = max(max_shed_viol, float(sc[c_bus1 - 1] - c_mw))

    # Apparent-power MVA thermal limits (OPF_FLOW_LIM = 0, both ends)
    max_mva_viol = 0.0
    key_flows = {}
    key_set = {9259, 9262, 8887, 9289, 9290, 9291, 8801, 9860, 9251}
    for k, bp in enumerate(br_params):
        if bp is None:
            continue
        f, t, yff, yft, ytf, ytt, rate_a = bp
        Sf = V[f] * np.conj(yff * V[f] + yft * V[t]) * base_mva
        St = V[t] * np.conj(ytf * V[f] + ytt * V[t]) * base_mva
        if rate_a > 0.0:
            max_mva_viol = max(max_mva_viol, abs(Sf) - rate_a, abs(St) - rate_a)
        if k in key_set:
            pct = 100.0 * max(abs(Sf), abs(St)) / rate_a if rate_a > 0.0 else 0.0
            key_flows[k] = (Sf.real, Sf.imag, St.real, St.imag, rate_a, pct)

    rep_cost = float(sol["reported_fuel_cost_usd_h"])
    if not math.isfinite(rep_cost):
        raise ValueError("Non-finite reported_fuel_cost_usd_h")
    cost_diff = abs(fuel_cost - rep_cost)
    cost_rel = cost_diff / max(1.0, abs(fuel_cost))
    metrics = {
        "nat_mw": float(np.sum(sn)),
        "dc_mw": float(np.sum(sc)),
        "fuel_cost": fuel_cost,
        "max_p_mis_mw": max_p_mis,
        "max_q_mis_mvar": max_q_mis,
        "max_v_viol_pu": max_v_viol,
        "max_pg_viol_mw": max_pg_viol,
        "max_qg_viol_mvar": max_qg_viol,
        "max_mva_viol_mva": max_mva_viol,
        "max_shed_viol_mw": max_shed_viol,
        "cost_diff_usd_h": cost_diff,
        "cost_rel": cost_rel,
    }
    for k, val in metrics.items():
        if not math.isfinite(val):
            raise ValueError(f"Non-finite computed metric '{k}': {val}")
    return {
        "name": sol["case_name"],
        **metrics,
        "key_flows": key_flows,
    }


def main():
    sol_paths = sorted((ROOT / "data/solutions").glob("*.sol.json.gz"))
    print("=" * 92)
    print(f"1. INDEPENDENT COMPLEX-YBUS VERIFICATION OF ALL {len(sol_paths)} TABLE-IX STATE-1137 SOLUTIONS")
    print("=" * 92)
    mpc_cache = {}
    results = {}
    for spath in sol_paths:
        with gzip.open(spath, "rt", encoding="utf-8") as gz:
            sol = json.load(gz)
        m_name = sol["matpower_case"]
        if m_name not in mpc_cache:
            mpc_cache[m_name] = parse_matpower_m(ROOT / "data/cases" / m_name)
        res = verify_solution(mpc_cache[m_name], sol)
        results[res["name"]] = res
        print(
            f"  {res['name']:20s} | nat={res['nat_mw']:7.3f} dc={res['dc_mw']:6.2f} MW | "
            f"dP={res['max_p_mis_mw']:.2e} MW dQ={res['max_q_mis_mvar']:.2e} Mvar | "
            f"V/Pg/Qg/MVA={res['max_v_viol_pu']:.0f}/{res['max_pg_viol_mw']:.0f}/"
            f"{res['max_qg_viol_mvar']:.0f}/{res['max_mva_viol_mva']:.0f} | "
            f"dCost={res['cost_diff_usd_h']:.2e} (rel={res['cost_rel']:.2e})"
        )
        assert res["max_p_mis_mw"] < 1e-4
        assert res["max_q_mis_mvar"] < 1e-4
        assert res["max_v_viol_pu"] == 0.0
        assert res["max_pg_viol_mw"] == 0.0
        assert res["max_qg_viol_mvar"] == 0.0
        assert res["max_mva_viol_mva"] == 0.0
        assert res["cost_rel"] < 1e-12

    print("\n" + "=" * 92)
    print("2. SIGNED FLOWS THROUGH BINDING CIRCUITS (r = 1, TERMINAL A IN DIRECTION A -> B)")
    print("=" * 92)
    # (branch_idx, label, use_to_end)
    rows_spec = [
        (9259, "br 9259 (40852->40853, 970.81 MVA)", True),
        (9262, "br 9262 (40853->40966, 260.26 MVA)", False),
        (8887, "br 8887 (40853->40558, 202.13 MVA)", False),
        (9289, "br 9289-9291 (40883->40958, 205.24)", False),
        (8801, "br 8801 (40526->40502, 126.40 MVA)", True),
        (9860, "br 9860 (50338->50339, 132.03 MVA)", True),
        (9251, "br 9251-9253 (40851->40852, 1607)", True),
    ]
    cols_spec = [
        ("Ctrl", "st1137_ctrl_r1"),
        ("40852 up", "st1137_40852_r1"),
        ("40851 up", "st1137_40851_r1"),
        ("40860 dn", "st1137_40860_r1"),
        ("40515 dn", "st1137_40515_r1"),
    ]
    hdr = f"{'Circuit':38s} | " + " | ".join(f"{c[0]:19s}" for c in cols_spec)
    print(hdr)
    print("-" * len(hdr))
    for bidx, blbl, use_to in rows_spec:
        cells = []
        for _, cname in cols_spec:
            pf, qf, pt, qt, _, pct = results[cname]["key_flows"][bidx]
            p, q = (pt, qt) if use_to else (pf, qf)
            cells.append(f"{p:+6.1f}/{q:+6.1f} ({pct:5.1f}%)")
        print(f"{blbl:38s} | " + " | ".join(cells))

    print("\n" + "=" * 92)
    print("3. PARALLEL-THERMAL DEDUPLICATION ABLATION SUMMARY (br 9290, 9291)")
    print("=" * 92)
    ab_rows = list(csv.DictReader(open(ROOT / "data/reference_results/state1137_dedup_ablation.csv")))
    for pol in ("equal", "voll_2", "voll_10", "native_first"):
        sub = [r for r in ab_rows if r["policy"] == pol]
        co = Counter(r["orig_conv_tier"] for r in sub)
        cd = Counter(r["dedup_conv_tier"] for r in sub)
        overlap_nc = sum(1 for r in sub if r["orig_conv_tier"] == "non_converged" and r["dedup_conv_tier"] == "non_converged")
        exp_nc = co["non_converged"] * cd["non_converged"] / len(sub)
        sn_o = sum(float(r["orig_nat_mw"]) for r in sub)
        sn_d = sum(float(r["dedup_nat_mw"]) for r in sub)
        print(
            f"  {pol:13s} | orig={co['strict']:3d}/{co['acceptable']:3d}/{co['non_converged']:3d} "
            f"-> dedup={cd['strict']:3d}/{cd['acceptable']:3d}/{cd['non_converged']:3d} | "
            f"nc_overlap={overlap_nc:2d} (rand_exp={exp_nc:4.1f}) | "
            f"sum_nat={sn_o:9.2f} -> {sn_d:9.2f} MW"
        )

    print("\n" + "=" * 92)
    print("4. REFERENCE POWERMODELS.JL + IPOPT 3.14 CROSS-CHECK SUMMARY")
    print("=" * 92)
    ipopt_ref = json.loads((ROOT / "data/reference_results/ipopt_reference_results.json").read_text())
    for k, v in ipopt_ref.items():
        print(
            f"  {k:26s} | {v['status']:14s} | t={v['solve_time_s']:5.1f}s | "
            f"nat={v['nat_mw']:8.4f} dc={v['dc_mw']:7.3f} MW | fuel=${v['fuel_cost_usd_h']:12.2f}/h"
        )
    print("\nALL INDEPENDENT CHECKS PASSED.")


if __name__ == "__main__":
    main()
