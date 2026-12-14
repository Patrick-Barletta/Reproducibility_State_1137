#!/usr/bin/env python3
"""Generate the control-test case files for ACTIVSg10k State 1137.

Every variant is derived from a case already archived in data/cases/ by editing
only the fields named below, so each control differs from its parent case in
exactly one respect. Nothing in data/cases/ is modified.

Usage (from the repository root):
    python3 scripts/make_control_cases.py
    python3 scripts/make_control_cases.py --root /path/to/repo --out /path/to/outdir

Writes to data/controls/ by default:
    T1a_ctrl_pmin0.m              control, Pmin = 0 on the deep-pocket units
    T1b_40860_r1_pmin0.m          +500 MW at 40860 (r = 1), same Pmin relaxation
    T3_ctrl_mask_9150_9261.m      control with br 9065 restored (mask [9150, 9261])
    T4a_40515_r1p25.m             +500 MW at 40515, unity pf, r = 1.25
    T4b_40515_r1p25_pf095.m       +500 MW at 40515, 0.95 lagging pf, r = 1.25
    T4c_40515_r1p30.m             +500 MW at 40515, unity pf, r = 1.30
plus a matching .meta.json for each (same schema as data/cases/*.meta.json).
T2 (active-power-only branch limits) needs no new case file: it is a solver
option applied to data/cases/st1137_ctrl_elastic.m by scripts/solve_controls.jl.

Dependencies: Python standard library only.
"""
import argparse
import gzip
import json
import math
from pathlib import Path

N_REAL_GEN = 2485
V_NAT = 50000.0
CAMPUS_MW = 500.0
DEEP_LMP_THRESHOLD = -5000.0          # USD/MWh, control-solution active LMP
BR_9065_ROW_1BASED = 9066             # 0-based branch 9065
CAMPUS_40515_BUS_I = 6907             # 1-based bus_i of ACTIVSg10k bus 40515

# Units the selection rule must return (0-based gen row, ACTIVSg10k bus ID, Pmin MW).
# Kept here so a change in the rule or the archive cannot silently change the test.
EXPECTED_DEEP_UNITS = [
    (1720, 40768, 31.43), (1721, 40769, 45.98), (1722, 40770, 33.18),
    (1724, 40772, 17.01), (1725, 40772, 20.14),
    (1781, 40854, 72.69), (1782, 40855, 53.76), (1783, 40856, 27.87),
    (1784, 40857, 19.53), (1785, 40858, 4.32), (1786, 40859, 10.94),
]

# Column positions (0-based token index within a row)
GEN_BUS, GEN_QMAX, GEN_QMIN, GEN_STATUS, GEN_PMAX, GEN_PMIN = 0, 3, 4, 7, 8, 9
BUS_PD, BUS_QD = 2, 3
BR_FBUS, BR_TBUS, BR_STATUS = 0, 1, 10
COST_C1 = 5


class Case:
    """A MATPOWER .m file held as text lines so that edits touch single tokens."""

    def __init__(self, path: Path):
        self.lines = path.read_text().splitlines()
        self.blocks = {}
        for name in ("bus", "gen", "branch", "gencost"):
            start = next(i for i, l in enumerate(self.lines) if l.startswith(f"mpc.{name} = ["))
            end = next(i for i in range(start, len(self.lines)) if self.lines[i].strip() == "];")
            self.blocks[name] = (start, end)

    def nrows(self, block: str) -> int:
        start, end = self.blocks[block]
        return end - start - 1

    def tokens(self, block: str, row_1based: int):
        start, _ = self.blocks[block]
        return self.lines[start + row_1based].strip().rstrip(";").split()

    def set_token(self, block: str, row_1based: int, col: int, value: str):
        start, _ = self.blocks[block]
        toks = self.tokens(block, row_1based)
        toks[col] = value
        self.lines[start + row_1based] = "  " + " ".join(toks) + ";"

    def write(self, path: Path):
        path.write_text("\n".join(self.lines) + "\n")


def fmt(x: float) -> str:
    """Shortest decimal string that round-trips to the same float."""
    return repr(float(x))


def deep_pocket_units(root: Path, ctrl: Case):
    """Online real generators at buses whose control-solution LMP is below the threshold."""
    sol_path = root / "data" / "solutions" / "st1137_ctrl_r1.sol.json.gz"
    with gzip.open(sol_path, "rt") as fh:
        lam_p = json.load(fh)["lam_p_usd_mwh"]
    crosswalk = {}
    with open(root / "data" / "bus_id_crosswalk.csv") as fh:
        next(fh)
        for line in fh:
            parts = line.strip().split(",")
            crosswalk[int(parts[0])] = int(parts[2])       # bus_i (1-based) -> ACTIVSg10k bus ID
    units = []
    for g in range(1, N_REAL_GEN + 1):
        toks = ctrl.tokens("gen", g)
        bus_i = int(float(toks[GEN_BUS]))
        if float(toks[GEN_STATUS]) > 0 and lam_p[bus_i - 1] < DEEP_LMP_THRESHOLD:
            units.append((g - 1, crosswalk[bus_i], float(toks[GEN_PMIN])))
    return units


def relax_pmin(case: Case, units):
    for g0, _bus_id, pmin in units:
        toks = case.tokens("gen", g0 + 1)
        assert abs(float(toks[GEN_PMIN]) - pmin) < 1e-9, f"gen row {g0}: Pmin mismatch"
        case.set_token("gen", g0 + 1, GEN_PMIN, "0")


def copy_meta(src_meta: Path, dst_meta: Path, dc_ratio=None):
    meta = json.loads(src_meta.read_text())
    if dc_ratio is not None:
        n_dc = 0
        for item in meta["pf_constraints"]:
            if item[2] == "dc":
                item[1] = dc_ratio
                n_dc += 1
        assert n_dc == 1, "expected exactly one campus shedding generator"
    dst_meta.write_text(json.dumps(meta))


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--root", type=Path, default=Path(__file__).resolve().parent.parent)
    ap.add_argument("--out", type=Path, default=None)
    args = ap.parse_args()
    root = args.root
    cases = root / "data" / "cases"
    out = args.out or (root / "data" / "controls")
    out.mkdir(parents=True, exist_ok=True)

    def src(name):
        return cases / name, cases / name.replace(".m", ".meta.json")

    ctrl_m, ctrl_meta = src("st1137_ctrl_elastic.m")
    dn_m, dn_meta = src("st1137_40860_elastic_r1.m")
    ring_m, ring_meta = src("st1137_40515_elastic_r1.m")

    # ---- T1: lift the minimum-output floor on the deep-pocket units ----------------
    units = deep_pocket_units(root, Case(ctrl_m))
    assert units == EXPECTED_DEEP_UNITS, f"selection rule returned {units}"
    total_pmin = sum(u[2] for u in units)
    print(f"T1 deep-pocket units (control LMP < {DEEP_LMP_THRESHOLD:,.0f} USD/MWh): "
          f"{len(units)} units, {total_pmin:.2f} MW at Pmin")
    for g0, bus_id, pmin in units:
        print(f"    gen row {g0} (0-based)  bus {bus_id}  Pmin {pmin:.2f} MW -> 0")

    c = Case(ctrl_m)
    relax_pmin(c, units)
    c.write(out / "T1a_ctrl_pmin0.m")
    copy_meta(ctrl_meta, out / "T1a_ctrl_pmin0.meta.json")

    c = Case(dn_m)
    relax_pmin(c, units)
    c.write(out / "T1b_40860_r1_pmin0.m")
    copy_meta(dn_meta, out / "T1b_40860_r1_pmin0.meta.json")

    # ---- T3: restore br 9065, leaving the two-branch mask [9150, 9261] --------------
    c = Case(ctrl_m)
    toks = c.tokens("branch", BR_9065_ROW_1BASED)
    assert (int(float(toks[BR_FBUS])), int(float(toks[BR_TBUS]))) == (7282, 7085), "branch row 9066 is not br 9065"
    assert float(toks[BR_STATUS]) == 0.0, "br 9065 is expected to be out of service in the archived case"
    c.set_token("branch", BR_9065_ROW_1BASED, BR_STATUS, "1")
    c.write(out / "T3_ctrl_mask_9150_9261.m")
    copy_meta(ctrl_meta, out / "T3_ctrl_mask_9150_9261.meta.json")
    print("T3 br 9065 (40890 <-> 40693) restored; br 9150 and br 9261 remain out")

    # ---- T4: priority ratio and power factor at 40515 ----------------------------------
    def campus_variant(name, r, pf):
        c = Case(ring_m)
        dc_row = c.nrows("gen")                                   # campus shedding generator is the last row
        gt = c.tokens("gen", dc_row)
        assert int(float(gt[GEN_BUS])) == CAMPUS_40515_BUS_I and float(gt[GEN_PMAX]) == CAMPUS_MW
        assert float(c.tokens("gencost", dc_row)[COST_C1]) == V_NAT
        c.set_token("gencost", dc_row, COST_C1, fmt(V_NAT / r))
        ratio = None
        if pf < 1.0:
            q_campus = round(CAMPUS_MW * math.tan(math.acos(pf)), 6)   # Mvar drawn by the campus
            ratio = q_campus / CAMPUS_MW
            bt = c.tokens("bus", CAMPUS_40515_BUS_I)
            c.set_token("bus", CAMPUS_40515_BUS_I, BUS_QD, fmt(round(float(bt[BUS_QD]) + q_campus, 6)))
            c.set_token("gen", dc_row, GEN_QMAX, fmt(q_campus))        # shed Q tracks shed P up to full curtailment
            c.set_token("gen", dc_row, GEN_QMIN, "0")
        c.write(out / f"{name}.m")
        copy_meta(ring_meta, out / f"{name}.meta.json", dc_ratio=ratio)
        extra = "" if ratio is None else f", campus Q = {q_campus:.3f} Mvar, shed ratio {ratio:.6f}"
        print(f"{name}: r = {r}, V_dc = {V_NAT / r:,.2f} USD/MWh, pf = {pf}{extra}")

    campus_variant("T4a_40515_r1p25", 1.25, 1.0)
    campus_variant("T4b_40515_r1p25_pf095", 1.25, 0.95)
    campus_variant("T4c_40515_r1p30", 1.30, 1.0)

    print(f"\nWrote 6 cases to {out}")


if __name__ == "__main__":
    main()
