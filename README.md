# Reproducibility Package: `ACTIVSg10k` State `1137` Forensic AC-OPF Case Study (v13)

This standalone reproducibility package contains all standard MATPOWER `.m` network files, 15-digit verified AC-OPF solutions, full 1,031-column VoLL-sweep and deduplication-ablation tables, independent `PowerModels.jl + Ipopt` primal and KKT-dual (LMP) cross-checks, control-ablation cases, M-DCF-v5 outage-model parameters and 1,528-state / 1,028-site ensemble manifests, bus-ID crosswalks, and open-source verification scripts needed to independently verify every numerical claim in [CASE_STUDY_STATE_1137.md](CASE_STUDY_STATE_1137.md) and [CONTROLS.md](CONTROLS.md) using only Python (`numpy`/`scipy`) and Julia (`PowerModels.jl v0.21.7` + `Ipopt 3.14`).

---

## Package Contents

```text
repro_state_1137/
├── LICENSE                                   # MIT (scripts) + CC BY 4.0 (data/docs) & ACTIVSg10k attribution
├── README.md
├── CASE_STUDY_STATE_1137.md                  # Full forensic case study & diagnostic appendix (v13)
├── CONTROLS.md                               # Independent causal-control & ablation protocol/results (T1-T4)
├── STATE_1137_V13_CHANGELOG.md               # v12 -> v13 change log, errata & exhaustive audit summary
├── requirements.txt                          # Python dependencies (numpy, scipy)
├── data/
│   ├── bus_id_crosswalk.csv                  # 1-based MATPOWER bus_i <-> 0-based idx <-> ACTIVSg10k Bus ID & Area
│   ├── cases/
│   │   ├── st1137_40852_inelastic.m          # Pure inelastic upstream 500 kV rescue (Bus 40852)
│   │   ├── st1137_40851_inelastic.m          # Pure inelastic upstream 765 kV rescue (Bus 40851)
│   │   ├── st1137_ctrl_elastic.m             # Control (no campus), constant-PF elastic VoLL=$50,000/MWh
│   │   ├── st1137_40860_elastic_r1.m         # Downstream 500 kV (Bus 40860), r = 1
│   │   ├── st1137_40515_elastic_r1.m         # Downstream metro ring (Bus 40515), r = 1
│   │   ├── st1137_40860_elastic_r2.m         # Downstream 500 kV (Bus 40860), r = 2 (500 MW snap)
│   │   ├── st1137_466_elastic_r1.m           # Deduplication diagnostic col 466 (bus 4081 1-based), r = 1
│   │   └── *.meta.json                       # Generator counts & constant-PF shedding ratios for elastic runs
│   ├── controls/                             # Causal-control MATPOWER cases (T1a/T1b Pmin=0, T3 2-line, T4a-c VoLL/PF)
│   │   ├── T1a_ctrl_pmin0.m                  # + T1a_ctrl_pmin0.meta.json
│   │   ├── T1b_40860_r1_pmin0.m              # + T1b_40860_r1_pmin0.meta.json
│   │   ├── T3_ctrl_mask_9150_9261.m          # + T3_ctrl_mask_9150_9261.meta.json
│   │   ├── T4a_40515_r1p25.m                 # + T4a_40515_r1p25.meta.json
│   │   ├── T4b_40515_r1p25_pf095.m           # + T4b_40515_r1p25_pf095.meta.json
│   │   └── T4c_40515_r1p30.m                 # + T4c_40515_r1p30.meta.json
│   ├── ensemble/                             # M-DCF-v5 outage-model parameters, 1,528-state summaries & 1,028-site manifest
│   │   ├── tail_validation5_dev_full.json    # BPA M-DCF-v5 outage-model calibration parameters
│   │   ├── umm_system_fit.json               # UMM M-DCF-v5 outage-model calibration parameters
│   │   ├── kernel_calibration.json           # M-DCF-v5 spatiotemporal kernel parameters
│   │   ├── cascade_transfer.json             # Frozen regional transfer fits on ACTIVSg2000 & ACTIVSg10k
│   │   ├── case_ACTIVSg10k.manifest.txt      # 1,528 state masks + control + 2 portfolios + 1,028 single-site placements
│   │   ├── portfolio_bus_lists.csv           # Explicit bus lists for high_degree and low_degree portfolios
│   │   ├── case_ACTIVSg10k.screen_summary.json      # v13 1,528-state (1,575,368-cell) pf=1.0 screening summary
│   │   ├── case_ACTIVSg10k_pf95.screen_summary.json # v13 targeted pf=0.95 screening summary
│   │   ├── audit_screen_ctrl.json            # Independent Rust complex-Ybus audit of all 1,516 converged controls
│   │   └── screen_funnel_diff.json           # Byte-parity diff over all 1,575,368 screened cells (v12 vs v13)
│   ├── solutions/                            # 11 full 15-digit AC-OPF solutions (Table IX, gzipped JSON)
│   │   ├── st1137_ctrl_r1.sol.json.gz
│   │   ├── st1137_ctrl_dedup_r1.sol.json.gz
│   │   ├── st1137_col466_dedup_r1.sol.json.gz
│   │   ├── st1137_40852_r1.sol.json.gz
│   │   ├── st1137_40851_r1.sol.json.gz
│   │   ├── st1137_40860_r1.sol.json.gz
│   │   ├── st1137_40515_r1.sol.json.gz
│   │   ├── st1137_40860_r2.sol.json.gz
│   │   ├── st1137_40860_r1000.sol.json.gz
│   │   ├── st1137_40515_r2.sol.json.gz
│   │   └── st1137_40515_r1000.sol.json.gz
│   └── reference_results/
│       ├── ipopt_reference_results.json      # Reference PowerModels.jl v0.21.7 + Ipopt 3.14 primal solutions
│       ├── state1137_voll_sweep.csv          # All 1,031 columns × 10 VoLL policies on State 1137 (v13)
│       ├── state1137_dedup_ablation.csv      # All 1,031 columns × 4 policies (v13 orig vs. br 9290/9291 dedup)
│       ├── state1137_v12_claims_register.csv # Complete v12 claims register (171 ArcWake/audit rows + DC/Ipopt)
│       ├── step4d_all171_register_diff.txt   # Exact v12 vs. v13 register comparison (tag state1137-v13-freeze-r2)
│       └── ipopt_duals/                      # Reference PowerModels.jl + Ipopt 3.14 KKT dual (LMP) cross-check
│           ├── st1137_ctrl_vnat50000.ipopt_duals.json
│           ├── st1137_ctrl_vnat5000.ipopt_duals.json
│           ├── st1137_40515_r1.ipopt_duals.json
│           ├── st1137_40860_r1.ipopt_duals.json
│           ├── st1137_col0_vnat5000.sol.json.gz     # v13 GPU V_nat=$5,000/MWh LMP sensitivity solution
│           └── ipopt_duals_comparison.txt           # Recorded 19-check dual parity table
└── scripts/
    ├── verify_ybus.py                        # Standalone NumPy/SciPy complex-Ybus verifier with non-finite guards (~5 s)
    ├── compare_ipopt_duals.py                # Reproduces all 19 KKT dual/LMP/threshold cross-checks (~1 s)
    ├── dc_preview.py                         # Fast DC-OPF preview of control tests T1-T4 (~2 s)
    ├── make_control_cases.py                 # Generates data/controls/ MATPOWER .m cases from data/cases/
    ├── solve_powermodels.jl                  # Standalone PowerModels.jl + Ipopt 3.14 primal solver (~9 min)
    ├── solve_ipopt_duals.jl                  # Standalone PowerModels.jl + Ipopt 3.14 KKT dual solver (~8 min)
    ├── solve_controls.jl                     # Standalone PowerModels.jl + Ipopt 3.14 solver for data/controls/
    ├── Project.toml                          # Pinned Julia package specification ([compat] bounds)
    └── Manifest.toml                         # Exact resolved Julia dependency manifest (Julia 1.11.5)
```

---

## Quick Verification (~6 seconds, Python only)

1. **Primal complex-$Y_{\text{bus}}$ verification & Table VI/VIII/IX/X reproduction (~5 s):**
   Verifies full nonlinear complex-$Y_{\text{bus}}$ KCL balance, `[0.90, 1.10]` p.u. voltage limits, generator $P/Q$ limits, exact apparent-power MVA thermal limits (`OPF_FLOW_LIM = 0`, both ends), constant-PF load shedding bounds, non-finite rejection across all fields, and quadratic fuel-cost reconstruction across all 11 Table-IX 15-digit solutions, then reproduces the signed-flow table and parallel-thermal deduplication ablation summary:

```bash
pip install -r requirements.txt
python3 scripts/verify_ybus.py
```

Expected assertions (all pass):
- `max |ΔP| <= 7.33 × 10⁻⁶ MW`, `max |ΔQ| <= 1.59 × 10⁻⁵ Mvar`
- `0.0` voltage, generator $P/Q$, and apparent-power MVA thermal limit violations (including `205.240 / 205.240 MVA` on all three parallel circuits `br 9289–9291`)
- `max |Δcost| <= 5.12 × 10⁻⁹ USD/h` (`<= 2.00 × 10⁻¹⁵` relative)

2. **KKT dual (LMP & VoLL-threshold) cross-check (~1 s):**
   Compares stored v13 GPU bus multipliers against the reference `PowerModels.jl v0.21.7 + Ipopt 3.14` KKT duals across all 19 dual/LMP/threshold checks (`L01–L09`, `P01`, `P04`, `V02–V09`) and full 10,000-bus / Area-9 distributions:

```bash
python3 scripts/compare_ipopt_duals.py
```

---

## Full External KKT Optimality Cross-Checks (Julia + PowerModels.jl v0.21.7 + Ipopt 3.14)

Instantiate the pinned Julia environment once:

```bash
julia --project=scripts -e 'using Pkg; Pkg.instantiate()'
```

1. **Headline primal cases (~9 min):** Solves all 6 standard MATPOWER `.m` cases from scratch (`ACPPowerModel`, `build_opf`, `Ipopt`/`MUMPS`, `tol = 1e-6`, `max_iter = 800`), writing to `output_ipopt/*.ipopt.json` for comparison against `data/reference_results/ipopt_reference_results.json`:

```bash
julia --project=scripts scripts/solve_powermodels.jl
# Or a single case (~1 min):
julia --project=scripts scripts/solve_powermodels.jl st1137_40852_inelastic.m
```

2. **KKT dual / LMP cross-check (~8 min):** Solves the 4 elastic cases with full KCL dual extraction, writing `output_ipopt_duals/*.ipopt_duals.json` (which can be passed directly to `scripts/compare_ipopt_duals.py output_ipopt_duals`):

```bash
julia --project=scripts scripts/solve_ipopt_duals.jl
python3 scripts/compare_ipopt_duals.py output_ipopt_duals
```

3. **Causal-control & ablation tests (`CONTROLS.md`):**

```bash
python3 scripts/dc_preview.py
julia --project=scripts scripts/solve_controls.jl
```

---

## Modeling Notes

- **Base network:** Synthetic 10,000-bus Western Interconnection grid (`ACTIVSg10k`, Texas A&M Electric Grid Test Case Repository), uniform `[0.90, 1.10]` p.u. bus voltage bounds, apparent-power MVA thermal limits (`rate_a > 0`), `baseMVA = 100.0`. ArcWake's State 1137 solves did not enforce branch angle-difference limits (`angmin`/`angmax`); `PowerModels.jl + Ipopt` enforced them and matched every headline objective, shedding total, and branch flow.
- **Frozen build:** v13 outputs come from tag `state1137-v13-freeze-r2` (`3ab79628edafab1866ad9bfa5fbb600dd481795f`); v12 outputs are bit-for-bit reproducible from the tagged history (`5daa33e`).
- **Contingency `state 1137`:** Triple 500 kV outage in Area 9 (`br 9065`, `br 9150`, `br 9261` in 0-based indexing; rows `9066`, `9151`, `9262` in 1-based MATPOWER `mpc.branch`). All buses remain electrically connected (`0` dead islands, `0` outaged generators).
- **Elastic constant-PF load shedding:** Each bus $i$ with positive native active demand $P_{d,i} > 0$ has a virtual shedding generator $p^{\text{shed}}_i \in [0, P_{d,i}]$ with linear cost $V_{\text{nat}} = \$50{,}000/\text{MWh}$ and exact constant-power-factor reactive coupling $q^{\text{shed}}_i = (Q_{d,i} / P_{d,i})\, p^{\text{shed}}_i$. Each 500 MW unity-PF data-center campus has an independent shedding variable $p^{\text{dc}} \in [0, 500]$ with $q^{\text{dc}} = 0$ and linear cost $V_{\text{dc}} = V_{\text{nat}} / r$ ($V_{\text{dc}} \ge \$50/\text{MWh} > \$34.774/\text{MWh}$ max generator marginal cost).
- **Indexing convention:** MATPOWER `.m` files use 1-based bus indices `1..10000` (`bus_i = internal_idx_0based + 1`). See `data/bus_id_crosswalk.csv` for the exact mapping to external `ACTIVSg10k` bus IDs.

---

## License and Attribution

Scripts (`scripts/*.py`, `scripts/*.jl`) are licensed under the **MIT License**. Documentation, reference tables, solution files, ensemble summaries, and modified MATPOWER `.m` files (`*.md`, `data/**`) are licensed under **CC BY 4.0**. The `.m` cases in `data/cases/` and `data/controls/` are modified derivatives of the Texas A&M `ACTIVSg10k` synthetic grid (Birchfield et al., *IEEE Trans. Power Syst.*, 2017; CC BY 4.0); see [LICENSE](LICENSE) for full attribution and the exact list of modifications.
