# State 1137 control tests

Predictions and decision rules below were written on 13 December 2026, before any of the AC control runs. They were derived from the public archive at commit `2845194` (`Reproducibility_State_1137`).

## How to run

```bash
python3 scripts/make_control_cases.py                 # writes 6 cases to data/controls/ (about 12 MB)
julia --project=scripts scripts/solve_controls.jl     # 7 AC solves; about 10 to 15 min at the archived solve times
pip install clarabel && python3 scripts/dc_preview.py # optional, 30 s: reproduces the DC preview table
```

Place `make_control_cases.py`, `dc_preview.py` and `solve_controls.jl` in `scripts/`. Nothing in `data/cases/` is modified.

Status of the tooling: both Python scripts were run against the archive, and each generated case was diffed against its parent to confirm only the intended fields changed. `solve_controls.jl` is `solve_powermodels.jl` plus two additions and has **not** been executed (no Julia was available where it was written), so treat its first run as its test.

## Summary

| Test | Question | Run | Prediction | Bears on |
|---|---|---|---|---|
| **T1a** | Does the control shortfall exist only because 11 units are held at minimum output? | Control, Pmin = 0 on those units | Native shed falls below 20 MW | Section IV framing |
| **T1b** | Does the downstream harm survive the same relaxation? | 40860, r = 1, same Pmin change | Native shed stays above 200 MW | Section IV asymmetry |
| **T2** | How much of the AC minus DC gap is reactive derating? | Control, active-power-only branch limits | None declared | Section III attribution |
| **T3** | Is br 9065 needed for the shortfall? | Control, br 9065 restored | Native shed near 0 | Section II-B |
| **T4a** | Is the unity-pf threshold above 1.25? | 40515, r = 1.25, unity | Campus uncurtailed, native 447.60 MW | Section V threshold |
| **T4b** | Does power factor alone flip the outcome? | 40515, r = 1.25, 0.95 lagging | Campus curtailed | Section V label |
| **T4c** | Is the unity-pf threshold below 1.30? | 40515, r = 1.30, unity | Campus curtailed | Section V threshold |

Order of importance: T1a, then T4a to T4c, then T2. T1b and T3 are confirmations.

## T1. Minimum-output floors

### What the archive shows

In the archived control solution (`st1137_ctrl_r1`):

- 95 buses in Areas 9 and 11 have a negative active LMP.
- All 44 online generators at those buses sit exactly at Pmin (2,438.62 MW in total).
- 11 of them sit at LMPs between −$9,622 and −$15,531/MWh: five units at buses 40768 to 40772 (147.74 MW) and six at buses 40854 to 40859 (189.11 MW), 336.85 MW together.
- Weighting each of those 11 floors by its LMP gives $3.74M/h, against a total shedding penalty of $4.66M/h (93.28 MW × $50,000). To first order, the floors on 11 units carry 80% of the control shortfall.
- In the archived 40852 campus solution the same 11 units are still at Pmin and their LMPs are between −$0.5 and +$7/MWh. The campus absorbs their output.

### DC preview

`dc_preview.py` is an independent DC model built from the archived case. It is not the paper's screening engine. It reproduces the paper's DC numbers to within 0.25 MW, then gives:

| DC case | Native shed (MW) | Paper DC |
|---|---:|---:|
| Control | 62.98 | 62.84 |
| +500 MW at 40852 | 0.00 | 0.00 |
| +500 MW at 40860 | 351.22 | 351.08 |
| +500 MW at 40515 | 339.89 | 339.68 |
| Control, br 9150 restored | 0.00 | 0.00 |
| **Control, Pmin = 0 on the 11 units** | **0.00** | |
| Control, Pmin = 0 on 40854 to 40859 only | 20.76 | |
| Control, Pmin = 0 on 40768 to 40772 only | 36.40 | |
| +500 MW at 40860, Pmin = 0 on the 11 units | 268.81 | |

The smallest runback of those 11 units that clears the DC shortfall is 326.4 MW of 336.85 MW.

### T1a: control, Pmin = 0 on the 11 units (AC)

- **Prediction:** native shed falls below 20 MW.
- **If at or below 20 MW:** the control shortfall is a consequence of fixed minimum-output floors. Section IV and the Limitations should say so, and the upstream campus should be described as doing the work of roughly 330 MW of generation runback.
- **If at or above 75 MW:** the floors are incidental and the mechanism is network through-flow. The paper stands as written and gains one sentence reporting this test.
- **In between:** report the split.

### T1b: 40860, r = 1, same relaxation (AC)

- **Prediction:** native shed stays above 200 MW (archived value 438.43 MW; the DC preview falls 23%).
- **If above 200 MW:** the downstream harm does not depend on the floors, so the siting asymmetry holds whatever T1a shows.
- **If below 100 MW:** the asymmetry is also conditional on the floors.

## T2. Active-power-only branch limits

- **Run:** `st1137_ctrl_elastic.m` with |P| ≤ S_max at both ends in place of √(P² + Q²) ≤ S_max. Everything else in the AC model is unchanged, including losses and voltage bounds.
- **Measure:** let S_P be the native shed. The derating share of the AC minus DC gap is (93.28 − S_P) / 30.44.
- **Prediction:** none declared. Branch-limit multipliers are not in the archive, so there is nothing to derive one from.
- **If S_P is below 78.06 MW** (share above 50%): "the dominant mechanism is reactive MVA derating" holds, and the paper can quote the share.
- **If S_P is at or above 78.06 MW:** attribute the gap to AC effects jointly (losses, voltage, derating) and quote the share.

## T3. Two-branch mask

- **Run:** control with br 9065 restored, leaving mask [9150, 9261].
- **Prediction:** native shed near 0. The DC preview gives 0.00 MW, and about 120 MW for a 40860 campus under the same mask against 351.22 MW with all three branches out.
- **If near 0:** br 9065 is load-bearing and the event is a true triple. Section II-B can state that restoring either br 9150 (state 1138) or br 9065 clears the shortfall.
- **If near 93 MW:** br 9065 is a passenger and the event is an N-2 at bus 40860.

## T4. Priority threshold and power factor at 40515

From the archived duals at the campus bus in `st1137_40515_r1` (λ_P = $39,082.1/MWh, λ_Q = $9,340.6/Mvarh), the value of shedding 1 MW of campus load is λ_P + tan(φ)·λ_Q:

| Campus power factor | Shed value ($/MWh) | Threshold r* = 50,000 / value |
|---|---:|---:|
| Unity | 39,082.1 | 1.279 |
| 0.95 lagging | 42,152.2 | 1.186 |
| 0.842 lagging (same as native bus 40575) | 45,066.7 | 1.110 |

V_dc is $45,454.5 at r = 1.1, $40,000.0 at r = 1.25 and $38,461.5 at r = 1.30. None of the ratios in the published sweep falls between 1.110 and 1.279, so the sweep cannot separate the power factors.

- **T4a (r = 1.25, unity):** campus uncurtailed and native shed 447.60 MW. This prediction is exact: below the threshold the solution is the r = 1 solution.
- **T4c (r = 1.30, unity):** campus curtailed by at least 0.01 MW. The sign is exact. The amount is not predicted.
- **T4b (r = 1.25, 0.95 lagging):** campus curtailed. This one is first order, with a 5% margin; the lagging campus also adds 164.34 Mvar of load, which should push prices further in the same direction.
- **If T4a and T4c both hold:** the threshold sits between 1.25 and 1.30, as the duals say.
- **If T4a holds and T4b curtails:** power factor alone flips the outcome at a fixed ratio. That is the direct demonstration of the reactive effect, as a shift in the threshold from about 1.28 to about 1.19.
- **If T4b does not curtail:** the power-factor effect is weaker than the duals imply, and the shielding should be described as locational.

Context for the wording of Section V: the shielding at r ≤ 1.1 does not need reactive power to explain it. Table IV's DC column shows the same 0.0 MW of campus curtailment at equal priority, and by the table above even a 0.842-pf campus would stay uncurtailed at r = 1.0, 1.02 and 1.1.

## Numbers to report from runs that already exist

No new solve is needed for these.

- **R1. DC at r = 1,000:** curtailed-site count and summed campus shed, as a row in Table VI between AC r = 1,000 and DC r = ∞. This separates AC versus DC physics from finite versus lexicographic priority.
- **R2. Control at V_nat = $5,000:** λ_P at buses 40852, 40860 and 40966. At $50,000 they are −0.311, +0.580 and +1.297 times V_nat (differential 0.891, span 1.608). If the multiples are similar at $5,000, quote the multiples alongside the dollar figures.

## Text fixes found in the archive

These need no runs.

1. **Bus 40852 balance.** br 9260, a 291.05 MVA 500/13.8 kV step-up from bus 40859, delivers 10.94 MW (one unit at its 10.94 MW Pmin). With it Table V closes: 3 × 304.44 + 10.94 = 924.26 MW. Fig. 1 and the "sole local bridge" sentence omit it.
2. **Summed campus shed at r = 1,000.** Table VI's 34,805.7 sums only columns at or above 0.01 MW (34,805.65). Table VII's 34,805.93 sums all 1,031 columns. Both are right; a footnote should say which is which.
3. **Area-9 voltage range.** The archived control solution gives [0.9518, 1.1000], with 14 Area-9 buses at the 1.10 ceiling. The paper says [0.948, 1.088]. Regenerate the range or state the subset. Because upper bounds are active, the accurate claim is that no Area-9 bus is within 0.05 p.u. of V_min.
4. **Native-load example in Section V.** In the archived 40515 solution, bus 40575 is fully shed (57.10 of 57.10 MW) with λ_P = $43,802.8 and λ_Q = $9,888.8, a marginal value of $50,141. The paper quotes $43,614.5 and $9,962.1, summing to $50,000.0. The partially shed buses in the archive, where the value is exactly $50,000.0, are 40502, 40518, 40544 and 40574.
5. **Table V, br 9860, column 830.** The paper has +66.0 / +4.5. The sending-end values are +66.08 / −1.27, as in the repository's case-study file.
6. **Control fuel cost.** The archived control solution reports $2,532,397.51 and 93.2846 MW. The paper and the sweep table report $2,532,392.62 and 93.2844 MW. They are different iterates on the flat valley; say which one is archived.
7. **Paper versus `CASE_STUDY_STATE_1137.md`.** Non-convergence change "−4 to −20" in the paper (correct, 65 to 61 at r = 2) against "−8 to −20" in the repository file; 1.49 MW against 1.48 MW for the last increment of recovered load.
