#!/usr/bin/env python3
"""Compare stored v13 GPU KKT duals against PowerModels.jl + Ipopt 3.14 KKT duals
across all 19 dual/LMP/threshold register checks (L01-L09, P01, P04, V02-V09) plus
full 10,000-bus and Area-9 dual distributions.

Reads ONLY files inside this reproducibility package (zero external paths).

Usage:
    python3 scripts/compare_ipopt_duals.py [ipopt_duals_dir]
Defaults to comparing against data/reference_results/ipopt_duals/.
"""
import csv
import gzip
import json
import math
import sys
from pathlib import Path
import numpy as np

PKG_ROOT = Path(__file__).resolve().parent.parent
SOLS_DIR = PKG_ROOT / "data" / "solutions"
REF_DUALS_DIR = PKG_ROOT / "data" / "reference_results" / "ipopt_duals"


def load_crosswalk(path: Path):
    bus_id_to_idx = {}
    area_by_idx = {}
    with path.open("r", encoding="utf-8", newline="") as f:
        for r in csv.DictReader(f):
            idx = int(r["internal_idx_0based"])
            bus_id_to_idx[int(r["activsg10k_bus_id"])] = idx
            area_by_idx[idx] = int(r["area"])
    nb = len(area_by_idx)
    area = [area_by_idx[i] for i in range(nb)]
    return bus_id_to_idx, area


def main():
    ip_dir = Path(sys.argv[1]).resolve() if len(sys.argv) >= 2 else REF_DUALS_DIR
    bus_id_to_idx, area = load_crosswalk(PKG_ROOT / "data" / "bus_id_crosswalk.csv")
    a9 = [i for i, a in enumerate(area) if a == 9]
    a9_11 = [i for i, a in enumerate(area) if a in (9, 11)]

    pairs = [
        ("ctrl_vnat50000", SOLS_DIR / "st1137_ctrl_r1.sol.json.gz",          ip_dir / "st1137_ctrl_vnat50000.ipopt_duals.json"),
        ("ctrl_vnat5000",  REF_DUALS_DIR / "st1137_col0_vnat5000.sol.json.gz", ip_dir / "st1137_ctrl_vnat5000.ipopt_duals.json"),
        ("40515_r1",       SOLS_DIR / "st1137_40515_r1.sol.json.gz",         ip_dir / "st1137_40515_r1.ipopt_duals.json"),
        ("40860_r1",       SOLS_DIR / "st1137_40860_r1.sol.json.gz",         ip_dir / "st1137_40860_r1.ipopt_duals.json"),
    ]
    gpu = {}
    ip = {}
    print("=== Primal / Objective Parity & Full 10,000-Bus Dual Parity (v13 GPU vs Ipopt 3.14) ===")
    for tag, gp, ip_p in pairs:
        gs = json.loads(gzip.open(gp, "rt", encoding="utf-8").read())
        ips = json.loads(ip_p.read_text(encoding="utf-8"))
        gpu[tag] = gs
        ip[tag] = ips
        glp, glq = np.array(gs["lam_p_usd_mwh"]), np.array(gs["lam_q_usd_mvarh"])
        ilp, ilq = np.array(ips["lam_p_usd_mwh"]), np.array(ips["lam_q_usd_mvarh"])
        dp = np.abs(glp - ilp)
        dq = np.abs(glq - ilq)
        dp9 = dp[a9]
        dq9 = dq[a9]
        print(f"\n[{tag}] Ipopt status={ips['status']} ({ips['solve_time_s']:.1f}s)")
        print(f"  fuel_cost: GPU={gs['reported_fuel_cost_usd_h']:.2f} | Ipopt={ips['fuel_cost_usd_h']:.2f} (diff={gs['reported_fuel_cost_usd_h']-ips['fuel_cost_usd_h']:+.2f})")
        print(f"  nat_mw   : GPU={gs['reported_nat_shed_mw']:.4f} | Ipopt={ips['nat_mw']:.4f} (diff={gs['reported_nat_shed_mw']-ips['nat_mw']:+.4f})")
        print(f"  ALL 10k  lam_p |diff| ($/MWh):  med={np.median(dp):.4f} p90={np.percentile(dp,90):.4f} p99={np.percentile(dp,99):.4f} max={np.max(dp):.4f}")
        print(f"  ALL 10k  lam_q |diff| ($/Mvarh): med={np.median(dq):.4f} p90={np.percentile(dq,90):.4f} p99={np.percentile(dq,99):.4f} max={np.max(dq):.4f}")
        print(f"  AREA 9   lam_p |diff| ($/MWh):  med={np.median(dp9):.4f} p90={np.percentile(dp9,90):.4f} max={np.max(dp9):.4f}")
        print(f"  AREA 9   lam_q |diff| ($/Mvarh): med={np.median(dq9):.4f} p90={np.percentile(dq9,90):.4f} max={np.max(dq9):.4f}")

    def eval_dual_claims(src):
        lp50 = np.array(src["ctrl_vnat50000"]["lam_p_usd_mwh"])
        lq50 = np.array(src["ctrl_vnat50000"]["lam_q_usd_mvarh"])
        lp5 = np.array(src["ctrl_vnat5000"]["lam_p_usd_mwh"])
        lp515 = np.array(src["40515_r1"]["lam_p_usd_mwh"])
        lq515 = np.array(src["40515_r1"]["lam_q_usd_mvarh"])
        lp860 = np.array(src["40860_r1"]["lam_p_usd_mwh"])
        lq860 = np.array(src["40860_r1"]["lam_q_usd_mvarh"])

        i852, i860, i966 = bus_id_to_idx[40852], bus_id_to_idx[40860], bus_id_to_idx[40966]
        i518, i515 = bus_id_to_idx[40518], bus_id_to_idx[40515]
        pock = [40768, 40769, 40770, 40771, 40772, 40854, 40855, 40856, 40857, 40858, 40859]
        plps = [lp50[bus_id_to_idx[b]] for b in pock]
        tan95 = math.tan(math.acos(0.95))
        tan842 = math.tan(math.acos(0.842))
        mv95 = lp515[i515] + tan95 * lq515[i515]
        mv842 = lp515[i515] + tan842 * lq515[i515]
        return {
            "L01 (lam_p 40852, 50k)":       lp50[i852],
            "L02 (lam_q 40852, 50k)":       lq50[i852],
            "L03 (lam_p 40860, 50k)":       lp50[i860],
            "L04 (lam_q 40860, 50k)":       lq50[i860],
            "L05 (jump 9261, 50k)":         lp50[i860] - lp50[i852],
            "L06 (jump 9261, 5k)":          lp5[i860] - lp5[i852],
            "L07 (Area-9 span, 50k)":       float(lp50[a9].max() - lp50[a9].min()),
            "L08 (Area-9 span, 5k)":        float(lp5[a9].max() - lp5[a9].min()),
            "L09 (lam_p 40966, 50k)":       lp50[i966],
            "P01 (# neg-LMP buses A9+11)":  float(sum(1 for i in a9_11 if lp50[i] < 0.0)),
            "P04_hi (max pocket LMP)":      float(max(plps)),
            "P04_lo (min pocket LMP)":      float(min(plps)),
            "V02 (lam_p 40518 @40515)":     lp515[i518],
            "V03 (lam_q 40518 @40515)":     lq515[i518],
            "V04 (lam_p 40515 @40515)":     lp515[i515],
            "V05 (lam_q 40515 @40515)":     lq515[i515],
            "V06 (r* pf=1.0 @40515)":       50000.0 / lp515[i515],
            "V07_mv (mv pf=0.95 @40515)":   mv95,
            "V07_r (r* pf=0.95 @40515)":    50000.0 / mv95,
            "V08_mv (mv pf=0.842 @40515)":  mv842,
            "V08_r (r* pf=0.842 @40515)":   50000.0 / mv842,
            "V09_u (r* pf=1.0 @40860)":     50000.0 / lp860[i860],
            "V09_95 (r* pf=0.95 @40860)":   50000.0 / (lp860[i860] + tan95 * lq860[i860]),
        }

    gv = eval_dual_claims(gpu)
    iv = eval_dual_claims(ip)
    print("\n=== ALL 19 DUAL / LMP / THRESHOLD CHECKS: v13 GPU vs IPOPT 3.14 (MUMPS) ===")
    print(f"  {'Claim':28s} | {'GPU (v13)':>12s} | {'Ipopt':>12s} | {'Abs Diff':>10s} | {'Rel Diff':>9s}")
    print("  " + "-" * 82)
    max_rel = 0.0
    for k in gv:
        g, i = gv[k], iv[k]
        ad = abs(g - i)
        rd = ad / max(1e-12, abs(i))
        max_rel = max(max_rel, rd)
        print(f"  {k:28s} | {g:12.3f} | {i:12.3f} | {ad:10.3f} | {rd:9.2e}")
    assert max_rel < 1e-3, f"Dual check exceeded 1e-3 relative tolerance: {max_rel}"
    print(f"\nALL 19 IPOPT DUAL CHECKS PASSED (max relative diff = {max_rel:.2e} < 1e-3).")


if __name__ == "__main__":
    main()
