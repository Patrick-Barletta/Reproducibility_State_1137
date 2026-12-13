# Reproducibility Package: `ACTIVSg10k` State `1137` Forensic AC-OPF Case Study

This standalone reproducibility package contains all standard MATPOWER `.m` network files, 15-digit verified AC-OPF solutions, full 1,031-column VoLL-sweep and deduplication-ablation tables, bus-ID crosswalks, and open-source verification scripts needed to independently verify every numerical claim in [CASE_STUDY_STATE_1137.md](CASE_STUDY_STATE_1137.md) using only Python (`numpy`/`scipy`) and Julia (`PowerModels.jl` + `Ipopt.jl`).

---

## Package Contents

```text
repro_state_1137/
├── README.md
├── CASE_STUDY_STATE_1137.md                  # Full forensic case study & diagnostic appendix
├── requirements.txt                          # Python dependencies (numpy, scipy)
├── data/
│   ├── bus_id_crosswalk.csv                  # 1-based MATPOWER bus_i <-> 0-based idx <-> ACTIVSg10k Bus ID
│   ├── cases/
│   │   ├── st1137_40852_inelastic.m          # Pure inelastic upstream 500 kV rescue (Bus 40852)
│   │   ├── st1137_40851_inelastic.m          # Pure inelastic upstream 765 kV rescue (Bus 40851)
│   │   ├── st1137_ctrl_elastic.m             # Control (no campus), constant-PF elastic VoLL=$50,000/MWh
│   │   ├── st1137_40860_elastic_r1.m         # Downstream 500 kV (Bus 40860), r = 1
│   │   ├── st1137_40515_elastic_r1.m         # Downstream metro ring (Bus 40515), r = 1
│   │   ├── st1137_40860_elastic_r2.m         # Downstream 500 kV (Bus 40860), r = 2 (500 MW snap)
│   │   └── *.meta.json                       # Generator counts & constant-PF shedding ratios for elastic runs
│   ├── solutions/                            # 9 full 15-digit AC-OPF solutions (primal + dual, gzipped JSON)
│   │   ├── st1137_ctrl_r1.sol.json.gz
│   │   ├── st1137_40852_r1.sol.json.gz
│   │   ├── st1137_40851_r1.sol.json.gz
│   │   ├── st1137_40860_r1.sol.json.gz
│   │   ├── st1137_40515_r1.sol.json.gz
│   │   ├── st1137_40860_r2.sol.json.gz
│   │   ├── st1137_40860_r1000.sol.json.gz
│   │   ├── st1137_40515_r2.sol.json.gz
│   │   └── st1137_40515_r1000.sol.json.gz
│   └── reference_results/
│       ├── ipopt_reference_results.json      # Reference PowerModels.jl v0.21.7 + Ipopt 3.14 solutions
│       ├── state1137_voll_sweep.csv          # All 1,031 columns × 10 VoLL policies on State 1137
│       └── state1137_dedup_ablation.csv      # All 1,031 columns × 4 policies (original vs. br 9290/9291 dedup)
└── scripts/
    ├── verify_ybus.py                        # Standalone NumPy/SciPy complex-Ybus verifier (~5 s)
    ├── solve_powermodels.jl                  # Standalone PowerModels.jl + Ipopt 3.14 solver (~9 min)
    └── Project.toml                          # Julia package specification
```

---

## Quick Verification (~5 seconds, Python only)

Verifies full nonlinear complex-$Y_{\text{bus}}$ KCL balance, `[0.90, 1.10]` p.u. voltage limits, generator $P/Q$ limits, exact apparent-power MVA thermal limits (`OPF_FLOW_LIM = 0`, both ends), constant-PF load shedding bounds, and quadratic fuel-cost reconstruction across all 9 headline 15-digit solutions, then reproduces the signed-flow table and parallel-thermal deduplication ablation summary:

```bash
pip install -r requirements.txt
python3 scripts/verify_ybus.py
```

Expected assertions (all pass):
- `max |ΔP| <= 7.33 × 10⁻⁶ MW`, `max |ΔQ| <= 1.59 × 10⁻⁵ Mvar`
- `0.0` voltage, generator $P/Q$, and apparent-power MVA thermal limit violations (including `205.240 / 205.240 MVA` on all three parallel circuits `br 9289–9291`)
- `max |Δcost| <= 5.12 × 10⁻⁹ USD/h` (`<= 2.00 × 10⁻¹⁵` relative)

---

## Full External KKT Optimality Cross-Check (~9 minutes, Julia + PowerModels.jl + Ipopt)

Solves all 6 standard MATPOWER `.m` cases from scratch using unmodified `PowerModels.jl` (`ACPPowerModel`, `build_opf`) and `Ipopt` (`MUMPS`, `tol = 1e-6`, `max_iter = 800`):

```bash
julia --project=scripts -e 'using Pkg; Pkg.instantiate()'
julia --project=scripts scripts/solve_powermodels.jl
```

To run a single case (e.g., the pure-inelastic upstream rescue at Bus `40852`, ~1 min):

```bash
julia --project=scripts scripts/solve_powermodels.jl st1137_40852_inelastic.m
```

Outputs are written to `output_ipopt/*.ipopt.json` and can be compared directly against `data/reference_results/ipopt_reference_results.json`.

---

## Modeling Notes

- **Base network:** Synthetic 10,000-bus Western Interconnection grid (`ACTIVSg10k`, Texas A&M Electric Grid Test Case Repository), uniform `[0.90, 1.10]` p.u. bus voltage bounds, apparent-power MVA thermal limits (`rate_a > 0`), `baseMVA = 100.0`, no branch angle-difference limits (`[-360°, +360°]`).
- **Contingency `state 1137`:** Triple 500 kV outage in Area 9 (`br 9065`, `br 9150`, `br 9261` in 0-based indexing; rows `9066`, `9151`, `9262` in 1-based MATPOWER `mpc.branch`). All buses remain electrically connected (`0` dead islands, `0` outaged generators).
- **Elastic constant-PF load shedding:** Each bus $i$ with positive native active demand $P_{d,i} > 0$ has a virtual shedding generator $p^{\text{shed}}_i \in [0, P_{d,i}]$ with linear cost $V_{\text{nat}} = \$50{,}000/\text{MWh}$ and exact constant-power-factor reactive coupling $q^{\text{shed}}_i = (Q_{d,i} / P_{d,i})\, p^{\text{shed}}_i$. Each 500 MW unity-PF data-center campus has an independent shedding variable $p^{\text{dc}} \in [0, 500]$ with $q^{\text{dc}} = 0$ and linear cost $V_{\text{dc}} = V_{\text{nat}} / r$ ($V_{\text{dc}} \ge \$50/\text{MWh} > \$34.774/\text{MWh}$ max generator marginal cost).
- **Indexing convention:** MATPOWER `.m` files use 1-based bus indices `1..10000` (`bus_i = internal_idx_0based + 1`). See `data/bus_id_crosswalk.csv` for the exact mapping to external `ACTIVSg10k` bus IDs.
