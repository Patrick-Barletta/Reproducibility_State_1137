#!/usr/bin/env python3
"""DC-OPF preview of the State 1137 control tests.

A small, independent DC model (lossless, b = 1/(x*tap), |P| <= rate_a, quadratic
fuel cost, VoLL load shedding at 50,000 USD/MWh) built directly from the archived
MATPOWER case. It is NOT the screening engine used in the paper. It is first
checked against the paper's own DC numbers, then used to preview what the AC
control tests T1 and T3 are likely to show. The AC runs in solve_controls.jl
remain the actual tests.

Usage (from the repository root):
    pip install numpy scipy clarabel
    python3 scripts/dc_preview.py
    python3 scripts/dc_preview.py --root /path/to/repo

Runtime: about 2 seconds per case.
"""
import argparse
import csv
import gzip
import json
import re
from pathlib import Path

import clarabel
import numpy as np
import scipy.sparse as sp

N_REAL_GEN = 2485
V_NAT = 50000.0
CAMPUS_MW = 500.0
DEEP_LMP_THRESHOLD = -5000.0


def parse_m(path: Path) -> dict:
    text = path.read_text()
    base = float(re.search(r"mpc\.baseMVA\s*=\s*([0-9eE.+\-]+)\s*;", text).group(1))

    def matrix(name):
        body = re.search(rf"mpc\.{name}\s*=\s*\[(.*?)\];", text, re.S).group(1)
        rows = []
        for raw in body.splitlines():
            line = raw.split("%")[0].strip().rstrip(";").strip()
            if line:
                rows.append([float(x) for x in line.split()])
        return np.array(rows)

    return {"baseMVA": base, "bus": matrix("bus"), "gen": matrix("gen"),
            "branch": matrix("branch"), "gencost": matrix("gencost")}


def dc_opf(mpc, bus_idx, pmin_zero=(), restore=(), campus=None, hold_up=()):
    """Solve the DC-OPF. Returns native shed (MW), fuel cost (USD/h) and dispatch.

    pmin_zero : 0-based real-generator rows whose Pmin is set to 0
    restore   : 0-based branch rows returned to service
    campus    : ACTIVSg10k bus ID receiving +500 MW of load (equal priority with native load)
    hold_up   : generator rows given a large negative cost, so they back down only as far
                as needed to avoid shedding (used for the minimum-runback number)
    """
    bus = mpc["bus"].copy()
    gen = mpc["gen"][:N_REAL_GEN].copy()
    br = mpc["branch"].copy()
    gc = mpc["gencost"][:N_REAL_GEN].copy()
    base = mpc["baseMVA"]
    nb = bus.shape[0]
    for k in restore:
        br[k, 10] = 1
    for g in pmin_zero:
        gen[g, 9] = 0.0
    for g in hold_up:
        gc[g, 4], gc[g, 5] = 0.0, -2000.0
    if campus is not None:
        bus[bus_idx[campus], 2] += CAMPUS_MW

    on = br[:, 10] > 0
    f = br[on, 0].astype(int) - 1
    t = br[on, 1].astype(int) - 1
    tap = np.where(br[on, 8] > 0, br[on, 8], 1.0)
    b = 1.0 / (br[on, 3] * tap)
    shift = np.deg2rad(br[on, 9])
    nl = int(on.sum())
    rows = np.arange(nl)
    Bf = sp.csr_matrix((np.r_[b, -b], (np.r_[rows, rows], np.r_[f, t])), shape=(nl, nb))
    Cft = sp.csr_matrix((np.r_[np.ones(nl), -np.ones(nl)], (np.r_[rows, rows], np.r_[f, t])), shape=(nl, nb))
    pf_inj = -b * shift
    Bbus = (Cft.T @ Bf).tocsr()
    pbus_inj = Cft.T @ pf_inj

    g_on = np.where(gen[:, 7] > 0)[0]
    ng = len(g_on)
    Cg = sp.csr_matrix((np.ones(ng), (gen[g_on, 0].astype(int) - 1, np.arange(ng))), shape=(nb, ng))
    load = np.where(bus[:, 2] > 0)[0]
    ns = len(load)
    Cs = sp.csr_matrix((np.ones(ns), (load, np.arange(ns))), shape=(nb, ns))
    ref = int(np.where(bus[:, 1] == 3)[0][0])

    # x = [theta (nb), pg (ng), shed (ns)], all in per unit
    n = nb + ng + ns
    A_bal = sp.hstack([Bbus, -Cg, -Cs], format="csc")
    b_bal = -(bus[:, 2] + bus[:, 4]) / base - pbus_inj
    ref_row = sp.csr_matrix(([1.0], ([0], [ref])), shape=(1, n))
    lim = br[on, 5] / base
    rated = lim > 0
    F = sp.hstack([Bf[rated], sp.csr_matrix((int(rated.sum()), ng + ns))], format="csc")
    eye = sp.identity(n, format="csc")
    lb = np.r_[np.full(nb, -np.inf), gen[g_on, 9] / base, np.zeros(ns)]
    ub = np.r_[np.full(nb, np.inf), gen[g_on, 8] / base, bus[load, 2] / base]
    has_lb, has_ub = np.isfinite(lb), np.isfinite(ub)
    A = sp.vstack([A_bal, ref_row, F, -F, eye[has_ub], -eye[has_lb]], format="csc")
    rhs = np.r_[b_bal, 0.0, lim[rated] - pf_inj[rated], lim[rated] + pf_inj[rated], ub[has_ub], -lb[has_lb]]
    cones = [clarabel.ZeroConeT(nb + 1), clarabel.NonnegativeConeT(len(rhs) - nb - 1)]
    q = np.r_[np.zeros(nb), gc[g_on, 5] * base, np.full(ns, V_NAT * base)]
    P = sp.diags(np.r_[np.zeros(nb), 2 * gc[g_on, 4] * base * base, np.zeros(ns)], format="csc")

    settings = clarabel.DefaultSettings()
    settings.verbose = False
    settings.max_iter = 400
    settings.tol_gap_abs, settings.tol_gap_rel, settings.tol_feas = 1e-9, 1e-10, 1e-9
    sol = clarabel.DefaultSolver(P, q, A, rhs, cones, settings).solve()
    status = str(sol.status)
    assert status in ("Solved", "AlmostSolved"), f"solver status {status}"
    x = np.array(sol.x)
    pg = x[nb:nb + ng] * base
    shed = x[nb + ng:] * base
    cost = mpc["gencost"][:N_REAL_GEN]
    fuel = float((cost[g_on, 4] * pg * pg + cost[g_on, 5] * pg + cost[g_on, 6]).sum())
    return {"shed_mw": max(0.0, float(shed.sum())), "fuel": fuel, "status": status,
            "pg": dict(zip(g_on.tolist(), pg.tolist()))}


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--root", type=Path, default=Path(__file__).resolve().parent.parent)
    root = ap.parse_args().root

    mpc = parse_m(root / "data" / "cases" / "st1137_ctrl_elastic.m")
    with open(root / "data" / "bus_id_crosswalk.csv") as fh:
        bus_idx = {int(r["activsg10k_bus_id"]): int(r["internal_idx_0based"]) for r in csv.DictReader(fh)}
    with gzip.open(root / "data" / "solutions" / "st1137_ctrl_r1.sol.json.gz", "rt") as fh:
        lam_p = np.array(json.load(fh)["lam_p_usd_mwh"])

    gen = mpc["gen"]
    gen_bus = gen[:N_REAL_GEN, 0].astype(int) - 1
    online = gen[:N_REAL_GEN, 7] > 0
    deep = [g for g in range(N_REAL_GEN) if online[g] and lam_p[gen_bus[g]] < DEEP_LMP_THRESHOLD]
    negative = [g for g in range(N_REAL_GEN) if online[g] and lam_p[gen_bus[g]] < 0]
    pmin_deep = float(sum(gen[g, 9] for g in deep))
    pmin_neg = float(sum(gen[g, 9] for g in negative))

    def row(label, paper, **kw):
        r = dc_opf(mpc, bus_idx, **kw)
        line = f"  {label:<58s} {r['shed_mw']:8.2f}"
        if paper:
            line += f"   {paper:>8s}"
        if r["status"] != "Solved":
            line += "   (reduced-accuracy solve)"
        print(line)
        return r

    print("Model check against the paper's DC numbers (Tables II and IV)")
    print(f"  {'case':<58s} {'shed MW':>8s}   {'paper':>8s}")
    row("control, mask [9065, 9150, 9261]", "62.84")
    row("+500 MW at 40852", "0.00", campus=40852)
    row("+500 MW at 40860", "351.08", campus=40860)
    row("+500 MW at 40515", "339.68", campus=40515)
    row("control, br 9150 restored (state 1138)", "0.00", restore=[9150])

    print(f"\nT1 preview: minimum-output floors ({len(negative)} online units sit at negative-LMP buses, "
          f"all at Pmin, {pmin_neg:.2f} MW)")
    print(f"  {'case':<58s} {'shed MW':>8s}")
    row(f"control, Pmin = 0 on the {len(deep)} deep-pocket units ({pmin_deep:.2f} MW)", "", pmin_zero=deep)
    row("control, Pmin = 0 on units at 40854-40859 only", "", pmin_zero=[g for g in deep if g >= 1781])
    row("control, Pmin = 0 on units at 40768-40772 only", "", pmin_zero=[g for g in deep if g < 1781])
    row("+500 MW at 40860, Pmin = 0 on the deep-pocket units", "", pmin_zero=deep, campus=40860)
    r = dc_opf(mpc, bus_idx, pmin_zero=deep, hold_up=deep)
    runback = sum(gen[g, 9] - r["pg"][g] for g in deep)
    print(f"  smallest runback of those units that clears the shortfall: {runback:.1f} MW of {pmin_deep:.2f} MW "
          f"(shed {r['shed_mw']:.2f} MW)")

    print("\nT3 preview: is br 9065 needed for the shortfall?")
    print(f"  {'case':<58s} {'shed MW':>8s}")
    row("control, br 9065 restored (mask [9150, 9261])", "", restore=[9065])
    row("+500 MW at 40860, br 9065 restored", "", restore=[9065], campus=40860)


if __name__ == "__main__":
    main()
