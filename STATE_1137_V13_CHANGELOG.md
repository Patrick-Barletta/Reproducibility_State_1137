# State 1137: v13 Change Log (`STATE_1137_V13_CHANGELOG.md`)

Started 16 December 2026 at 23:00, last revised 17 December at 04:57. Built by checking preprint v12 against its archived outputs with `state1137_v12_claims_register.csv`, then regenerating under the corrected solver. Written from reports pasted in conversation; the code and output files were not seen.

## 1. Summary

- **No conclusion of v12 changes.** Every headline cell is identical under the corrected solver: the control, both upstream rescues, both downstream sites at all three ratios, and the Ipopt-validated cases.
- **v12 is reproducible.** The v12 binary reproduces its outputs bit for bit, and so does the committed source built against the header at commit `5daa33e`.
- **The corrected build is `5daa33e` plus two fixes plus full-vector export.** NaN propagation alone changed nothing, which shows no NaN was swallowed in the equal or native_first sweeps. The residual fix changed only cells that reached the first-pass iteration cap.
- **Every converged cell is now audited:** 60,887 solutions, 0 rejections, 0 non-finite values, largest mismatch `9.46 × 10⁻⁵ MW` and `9.99 × 10⁻⁵ Mvar`, no limit violation. v12 audited 11.
- **The duals are independently checked.** All 19 LMP and threshold figures reproduce under Ipopt to within `8 × 10⁻⁴` relative.
- **The selection of state 1137 stands.** The screening sweep over all 1,528 promoted states is byte-identical under the corrected solver.
- **Of 171 register rows from ArcWake or the audit:** 126 identical, 28 inside tolerance or differing only in rounding, 17 changed. The changes are listed in Sections 2 and 3.

## 2. Errata: v12 prints a value its own archive does not support

| # | Where | v12 prints | Correct | Cause |
|---|---|---|---|---|
| E1 | Table V, 40766 (col 813), AC native at `r = 2` and `r = 1,000` | `34.86`, `34.86` | `34.89`, `34.98` | the `r = 1` value was copied across |
| E2 | Table VI, br 8887, 40851, P | `198.7` | `198.6` | rounded twice |
| E3 | Table VI, br 8887, 40860, Q | `18.4` | `18.3` | rounded twice |
| E4 | Table VI, br 8887, 40515, P | `201.4` | `201.3` | rounded twice |
| E5 | Table VI, br 9860, 40515, Q | `2.1` | `2.0` | rounded twice |
| E6 | Table VI, br 9251–9253, control, loading | `20.1%` | `20.0%` | rounded twice |
| E7 | Section V, `r*` at 0.842 lagging | `1.110` | `1.109` | rounded twice |
| E8 | Introduction, "955 of 957 strict-DC interrupted sites" | `955 of 957` | `953 of 957` single sites, or `955 of 959` placement columns | the 955 counts both portfolios and the 957 does not |

To confirm before v13: the Step 4 report labels column 819 as bus `40775`, where v12's Table V says `40805`. One of the two is a typo.

## 3. Changes in results under the corrected solver

| Where | v12 | Corrected | Why |
|---|---|---|---|
| Table VIII, equal, tiers | `175/760/96`; dedup `172/771/88` | `179/758/94`; dedup `171/775/85` | residual now evaluated at the returned iterate |
| Table VIII, voll_2, tiers | `164/802/65`; dedup `156/814/61` | `167/802/62`; dedup `156/816/59` | same |
| Table VIII, voll_10, tiers | `165/811/55`; dedup `179/807/45` | `166/811/54`; dedup `179/809/43` | same |
| Table VIII, native_first, tiers | `171/716/144`; dedup `152/755/124` | `172/721/138`; dedup `153/760/118` | same |
| Table VII and VIII, voll_10 campus sum | `8,282.9 MW` | `8,276.9 MW` | column 797 now converges, and its curtailment moves from `381.38` to `375.44 MW` |
| Section VI, non-converged cells per policy | "55 to 144" | 52 to 138 | counts fall by 0 to 12 per policy |
| Section VI, worst primal residual | `5.18 × 10⁻³ p.u.` | `5.98 × 10⁻³ p.u.` | measured at the returned iterate |
| Table V, low_degree (col 2) residuals | prim `5.74 × 10⁻⁶`, dual `3.43 × 10⁻⁶`, 219 it. | prim `1.17 × 10⁻⁵`, dual `9.89 × 10⁻⁶`, 220 it. | same; shedding and cost unchanged |
| Section VI, change in non-converged cells from dedup | `−4` to `−20` | `−3` to `−20` | per policy: `−9`, `−3`, `−11`, `−20` |
| Section VI, failure overlap, equal | 11 observed, 8.2 expected | 11 observed, 7.7 expected | from 94 and 85 cells |
| Section VI, failure overlap, voll_10 | 2 observed, 2.4 expected | 0 observed, 2.3 expected | from 54 and 43 cells |
| Section VI, median iterations of non-converged cells | 219 | 220 | counted after the final step |

The deduplication conclusion stands: failures before and after deduplication overlap about as often as chance predicts.

**Smaller notes from the same step.**

- A few non-converged cells now report their 220-iteration iterate where v12 kept the first-pass one. Column 465 under equal moves from `93.7031` to `93.4500 MW`, and column 1021 under native_first from `93.6977` to `93.3858`. Across ten policies the share reporting the 220-iteration iterate goes from 86.1% to 87.5%.
- The retry depends on which cells share its batch. Column 841 moved from acceptable to non-converged with no change to its own problem. v13 should state this.
- The cells re-solved at intermediate ratios fell from 697 to 693.
- Non-converged cells, measured: at unity power factor all 687 across ten policies are finite, 165 satisfy power balance to `10⁻⁴`, the median active mismatch is about `2 × 10⁻⁴ MW` and the largest `0.09 MW`. At 0.95 lagging they are worse: 715 cells across six policies, up to `0.30 MW` and `1.82 Mvar`. All unity-power-factor non-converged cells are on state 1137.

## 4. A table entry set by a non-converged cell

**Table VII, AC native_first, "Max Δnative" of `0.56 MW`.** It is column 565, non-converged at `r = 1,000`, and it is unchanged by the fix. Over strict and acceptable cells only, the entry is `0.51 MW`, set by the high_degree portfolio. The largest single site is `0.37 MW`. Every other row of that column is the same with or without the restriction. v13 should print `0.51` and name the restriction.

## 5. Measured termination noise

State 1137 has 957 columns whose campus is never curtailed at `r = 1` or at `r = 1,000`. Their two runs share one optimum, so the difference between them is termination noise. From the v12 archive:

| Tier pair | N | Native shedding difference, MW: median / p90 / p99 / max | Fuel cost difference, USD/h: median / max |
|---|---:|---|---|
| all | 957 | `0.007 / 0.039 / 0.222 / 0.399` | `243 / 8,870` |
| strict and strict | 25 | `0.007 / 0.014 / 0.018 / 0.020` | `223 / 857` |
| acceptable and acceptable | 490 | `0.003 / 0.032 / 0.090 / 0.202` | `164 / 8,870` |
| strict and acceptable | 228 | `0.009 / 0.023 / 0.094 / 0.132` | `331 / 3,768` |
| any non-converged | 214 | `0.016 / 0.114 / 0.305 / 0.399` | `759 / 7,681` |

v12 describes this variation as `0.01` to `0.07 MW`. That holds for about nine cells in ten and not for the tail. Fuel cost moves against shedding along the valley, so compare total objective.

## 6. Wording to correct

- **W1, non-converged cells.** Every such cell is retried to 220 iterations, and the reported iterate is the better of the two passes by primal residual.
- **W2, "sites".** The 955 is 953 single sites plus both portfolios, and the 118 also includes both portfolios. Use "placement columns".
- **W3, flat-valley variation.** Replace the `0.01` to `0.07 MW` statement with the table in Section 5.
- **W4, rounded bounds.** v12's DC cost-gap residual `1.14 × 10⁻⁴ USD/h` is a ceiling of `1.1303 × 10⁻⁴`, and the `6.70 × 10⁻⁹` residual at column 830 is a ceiling of `6.69 × 10⁻⁹`. Print them as upper bounds or print the computed values.
- **W5, audit scope.** Table IX covers 11 solutions. v13 can state the full audit of Section 1.

## 7. Predictions, as recorded before each step

| Prediction | Outcome |
|---|---|
| The harness reaches identical output once batch composition matches | held: source rebuild is bit-exact |
| Strict headline cells stay inside tolerance | held: identical |
| No accepted cell on state 1137 contains a NaN | held |
| Batch order alone flips 2% to 8% of tiers; revised to under 1% | not run; the shuffles were dropped |
| Residual fix moves the non-converged count by at most 15 | held: `−2`, `−3`, `−1`, `−6` in the four Table VIII policies, at most `−12` over ten |
| AC curtailed-column counts hold | held: `10`, `11`, `20`, `30`, `34`, `74` all unchanged |
| Native sums within 2 MW; campus sum at `r = 1,000` within 50 MW | held: native within `0.34 MW` |
| NaN fix alone is bit-identical | held: 0 of 24,930 rows |
| Rows with fewer than 119 iterations are bit-identical after the residual fix | missed as written: 9 rows; the iteration count was the wrong test, and first-pass rows are identical |
| No cell leaves tolerance | held |
| ArcWake and Ipopt agree on the bus-tie LMP jump within 2% | held: `0.004%` at `V_nat = $50,000/MWh`, `0.08%` at `$5,000/MWh` |
| The funnel: does another state fail like 1137 | no prediction made; outcome: no. All six screening outputs are byte-identical across 1,575,368 cells |

## 8. Still open

1. **Closed 17 December 05:17: duals against Ipopt.** All 19 dual-based figures in the register reproduce under PowerModels.jl v0.21.7 with Ipopt 3.14 on four cases, each `LOCALLY_SOLVED`. Relative agreement runs from `3 × 10⁻⁸` to `8 × 10⁻⁴`. The bus-tie jump is `$44,573.2/MWh` against Ipopt's `$44,575.1`, the Area-9 span `$80,389.2` against `$80,392.0`, the five `r*` thresholds agree to three decimals, and both solvers find 95 buses with negative LMP. The largest single-bus difference is `$16.98/MWh` at bus 40853 in the `$5,000/MWh` control, 0.21% of that case's span. v13 can state this in the cross-validation section.
2. **Closed 17 December 05:58: the funnel.** The screening sweep over all 1,528 promoted states, 1,575,368 cells, was rerun on the build with both fixes. All six outputs are byte-identical to v12: status, cost, residual, the two dead-load files and the failing-cell list. There are 0 status flips, 1,516 converged controls, 12 control-failing states and 12,465 failing cells across the same 56 states. The 1,516 converged controls all pass the audit. At 0.95 lagging, 57 states and 58,767 cells, there are 0 status flips and one passing cell that converged a pass earlier. Because both fixes were on and nothing moved, no NaN was swallowed in the FP32 screening path and the residual fix changes no screening outcome. State 1137 remains the only state with non-converged elastic cells. Not rerun: the DC stage that selects the 1,528 states from the 4.6-million-state sweep, which shares no code with the fixed solver.
3. **Freeze the corrected build.** The Step 4 and Step 5 outputs came from a scratch build. For v13 every number should come from one tagged commit:
   - commit the export, the Rust auditor and every script that produced or checked a v13 number, the recomputation and Ipopt-dual scripts included;
   - record the Julia package manifest and the Python environment next to them;
   - rebuild from the tag and rerun the full set from that binary: ten policies, the deduplicated case, 0.95 lagging, both screening sweeps and the debug runs, then audit and recompute the register. The minimum alternative is bit-exact parity of the tagged build against the scratch build on equal, native_first and the 0.95 screening sweep, with the scratch outputs archived and labelled as such;
   - archive with a manifest, leave the v12 archive untouched, and add the new archive to the off-machine copy.
4. **The application's own analysis.** The register was recomputed by scripts. The Rust analysis still has to reproduce the same 171 rows.
5. **The public repository** needs the corrected `verify_ybus.py`, the two solution vectors v12 did not ship, the register and this change log.
