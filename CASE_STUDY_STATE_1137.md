# Forensic Case Study: `case_ACTIVSg10k` State `1137` (`seed 1102`)

13 December 2026 · Public Reproducibility Companion

**One 30-minute EHV contingency—`state 1137` (`mask = [9065, 9150, 9261]`, `BPA_full` / `BPA_no_cross` `seed 1102`), selected *ex post* from the `1,528`-state `ACTIVSg10k` contingency panel as the most severe connected control shortfall in the sampled ensemble (unweighted graph-local enumeration finds larger connected shortfalls on `ACTIVSg10k`, up to `1,659.3 MW`, none of which occurred across `4,000` simulated cascade trajectories, bounding each below `0.092%` per trajectory), the sole state producing non-converged elastic AC-OPF cells, and the dominant DC contagion snapshot—simultaneously explains four headline phenomena across both the DC and AC curtailment studies:**

1. **Why AC shedding jumps `+48.4%` over DC with zero Area-9 voltage violations:** Reactive power (`297 Mvar`) surging through one saturated `970.81 MVA` 500/115 kV autotransformer (`br 9259`) eats `46.55 MW` of active thermal headroom (`58.69 MW` across the 6-branch Area-9 cut), raising control native shedding from `62.84 MW` (DC) to `93.28 MW` (AC) even though every Area-9 bus stays inside `[0.948, 1.088]` p.u.
2. **Why `state 1137` is the sole source of all non-converged elastic AC-OPF cells on `10k` (and the worst DC cost-gap outlier):** Simultaneous binding of three bitwise-identical parallel 115 kV circuits (`br 9289, 9290, 9291`, `7274 -> 7349`) creates an exact **rank-2 LICQ degeneracy** (driving DC's worst `voll_1000` cost-gap outlier), while the Appendix deduplication ablation falsifies LICQ-only causality and single-cell solver traces point to unregularized Newton oscillation (`dw = 0`) along `state 1137`'s `$50,000/MWh` flat valley (`$80,389/MWh` LMP span) at the `mu = 10⁻⁸` barrier floor as the dominant driver of the `55–144` non-converged AC tail.
3. **Why a single 500 kV bus tie separates a `93.28 MW` blackout cure from a `438.43 MW` metropolitan blackout:** Severing `br 9261` (`7243 <-> 7251`) opens a **`$44,573/MWh`** active LMP chasm (`-$15,563/MWh` at `40852` vs. `+$29,010/MWh` at `40860`). Placing a 500 MW data center on the upstream side (`40852` or `40851`) completely cures the `93.28 MW` control blackout (`0.00 MW` unserved, **saving `$31,570/h` in fuel** while serving 500 MW more load!); placing it on the downstream end of the same bus tie (`40860`) blows native shedding up `4.7×` to `438.43 MW`.
4. **Why `native_first` explodes to `957` interrupted sites in DC:** Under DC $r = \infty$, this single 30-minute snapshot accounts for **`955` of `957`** interrupted sites across the entire 10k grid (`476,729 MW` curtailed in 30 minutes).

*Note on indexing & solver formulation:* Internal bus and branch indices below are 0-based (external `ACTIVSg10k` MATPOWER Bus IDs are given in parentheses and in `data/bus_id_crosswalk.csv`). All AC-OPF results were computed with a primal-dual interior-point AC-OPF solver under uniform `[0.90, 1.10]` p.u. voltage bounds and exact apparent-power MVA thermal limits (`OPF_FLOW_LIM = 0`, both ends), and are independently verified in Python (complex-$Y_{\text{bus}}$) and Julia (`PowerModels.jl v0.21.7 + Ipopt 3.14 / MUMPS`) via the scripts in this package.

---

## 1. Physical anatomy & `seed 1102` timeline

In `BPA_full` and `BPA_no_cross`, `seed 1102` initiates at `t = 0.0 min` with a simultaneous triple 500 kV outage in Area 9 (`5,085.89 MVA` of rated 500 kV capacity + a 500 kV bus tie):

| Outaged branch (0-based) | Endpoints (bus idx · Bus ID · kV) | Rating (MVA) | $r$ / $x$ / $b_{\text{ch}}$ (p.u.) | Role in Area 9 |
|---|---|---:|---|---|
| `br 9261` (root) | `7243 (40852, 500 kV)` $\leftrightarrow$ `7251 (40860, 500 kV)` | unrated | `0.00027 / 0.00116 / 0.000` | 500 kV bus tie feeding metro 500 kV ring |
| `br 9150` | `7157 (40766, 500 kV)` $\leftrightarrow$ `7251 (40860, 500 kV)` | 2,553.69 | `0.00086 / 0.01503 / 1.275` | Primary 500 kV parallel feed into `40860` |
| `br 9065` | `7281 (40890, 500 kV, Bs=-160 Mvar)` $\leftrightarrow$ `7084 (40693, 500 kV)` | 2,532.20 | `0.00060 / 0.00792 / 0.763` | Parallel 500 kV trunk |

- **`t = 0.0 → 30.0 min` (`state 1137`, `mask=[9065, 9150, 9261]`):** Control (`col = 0`) fails inelastic AC-OPF (`93.28 MW` native shedding), so the screening gate routes all `1,031` columns directly to elastic recovery without screening `col >= 1` inelastically. Standalone pure-inelastic AC-OPF checks (verified by both our interior-point solver and `PowerModels.jl + Ipopt`) confirm that **exactly two** upstream sites—`40852` (`col 830`) and `40851` (`col 829`)—actually restore full inelastic AC-OPF feasibility (`0.000000 MW` shedding).
- **`t = 30.0 → 293.1 min` (`state 1138`, `mask=[9065, 9261]`):** Restoring `br 9150` immediately restores **`1,031 / 1,031`** AC feasibility (`0.00 MW` shedding everywhere).
- **`t = 293.1 → 6,626.0 min` (`state 1148`, `mask=[9261]`):** `1,031 / 1,031` AC-feasible (`0.00 MW` shedding).

**Substation topology:** Bus `7242` (`40851`, 765 kV) is a major Area-9 765 kV super-hub fed by two ~`4,000 MVA` 765 kV lines (`br 9148` from `40765`, `br 9215` from `40830`) and `530 MW` of local generation, stepping down via three parallel `1,607 MVA` 765/500 kV autotransformers (`br 9251–9253`, `4,821 MVA` total) into `bus 7243` (`40852`, 500 kV). Normally `br 9261` feeds `bus 7251` (`40860`, 500 kV), which fans out over five ~`2,500 MVA` 500 kV trunks to the Area-9 metropolitan 500 kV ring (`40507, 40513, 40517, 40554, 40562`). Severing `br 9261` and `br 9150` leaves **one `970.81 MVA` 500/115 kV autotransformer (`br 9259`, `40852 <-> 40853`)** as the sole local bridge from the 765/500 kV super-hub into the 115 kV subtransmission mesh.

---

## 2. AC vs. DC control autopsy (`col = 0`): reactive MVA derating without voltage collapse

| Quantity (`state 1137, col = 0`) | DC-OPF | Full Polar AC-OPF | Difference |
|---|---:|---:|---:|
| Control native shedding (MW) | 62.84 | **93.28** | **+30.44 MW (+48.4%)** |
| Native shedding buses (idx · Bus ID) | `6920/40529` (53.90), `6949/40558` (8.94) | `6920/40529` (65.98), `6919/40528` (22.86), `6949/40558` (4.44) | Full blackout of `40529` + spillover to `40528` |
| Production cost (USD/h) | $2,491,487.29 | $2,532,392.62 | +$40,905/h (out-of-merit AC redispatch) |
| Area-9 voltage range (p.u.) | N/A | `[0.948, 1.088]` | **Zero** Area-9 voltage violations |

**Binding thermal circuits in AC control (`col = 0`, 100.0% MVA limit at binding terminal):**

| Branch | Area · kV | Endpoints (Bus IDs) | $\|S\| / S_{\max}$ (MVA) | $P$ (MW) | $Q$ (Mvar) | Reactive MVA derating $S_{\max} - |P|$ (MW) |
|---|---|---|---:|---:|---:|---:|
| **`br 9259`** | 9 · 500/115 kV | `40852 -> 40853` (`7243->7244`) | 970.81 / 970.81 | 924.26 | **297.02** | **46.55 MW** |
| `br 9262` | 9 · 115 kV | `40853 -> 40966` (`7244->7357`) | 260.26 / 260.26 | 256.58 | 43.59 | 3.68 MW |
| `br 8887` | 9 · 115 kV | `40853 -> 40558` (`7244->6949`) | 202.13 / 202.13 | 200.72 | 23.82 | 1.41 MW |
| **`br 9289`** | 9 · 115 kV | `40883 -> 40958` (`7274->7349`) | 205.24 / 205.24 | 202.89 | 30.97 | 2.35 MW |
| **`br 9290`** | 9 · 115 kV | `40883 -> 40958` (`7274->7349`) | 205.24 / 205.24 | 202.89 | 30.97 | 2.35 MW |
| **`br 9291`** | 9 · 115 kV | `40883 -> 40958` (`7274->7349`) | 205.24 / 205.24 | 202.89 | 30.97 | 2.35 MW |
| `br 9860` | 10 · 161/115 kV | `50338 -> 50339` (`7747->7748`) | 132.03 / 132.03 | 131.10 | 15.60 | 0.93 MW |

**Mechanism:** Even with healthy voltages (`>= 0.948` p.u. across Area 9), reactive flow (`297.02 Mvar` on `br 9259` alone) consumes **`58.69 MW`** of active thermal headroom across the 6 Area-9 bottlenecks under exact MVA limits $\sqrt{P^2 + Q^2} \le S_{\max}$—invisible to DC-OPF's $|P| \le S_{\max}$ approximation.

---

## 3. Root cause of the unique IPM convergence tail: LICQ degeneracy + extreme VoLL ill-conditioning

Across all 56 AC-failing states on `case_ACTIVSg10k`, `state 1137` accounts for **100%** of all non-converged elastic cells (`55–144 / 1,031` across the 10 policies; `0` non-converged across the other `11,434` cells). Convergence tiers are defined as: **strict** (`prim, dual, comp <= 10⁻⁶`), **acceptable** (`iter >= 75`, `prim <= 10⁻⁷`, `comp <= 10⁻⁷`, `dual <= 3 × 10⁻³`), and **non-converged** (`nc`, reaches `max_iter = 220` without meeting strict or acceptable criteria).

Two distinct mechanisms operate on `state 1137`, separated directly by the deduplication diagnostic in the Appendix:

1. **Confirmed structural rank-2 LICQ degeneracy (`br 9289, 9290, 9291`):** The three bitwise-identical parallel 115 kV circuits between `40883` (`7274`) and `40958` (`7349`) all bind simultaneously at `205.24 / 205.24 MVA` ($\nabla h_{9289} \equiv \nabla h_{9290} \equiv \nabla h_{9291}$), costing the active constraint Jacobian 2 degrees of rank and driving DC-OPF's largest cost-gap outlier (`1.14 × 10⁻⁴ USD/h` at `voll_1000`).
2. **Dominant AC driver — `dw = 0` barrier-floor oscillation along a `$50,000/MWh` flat valley:** As shown by the deduplication ablation in the Appendix, removing the two redundant thermal limits (`br 9290, 9291`) leaves the median dual residual unchanged (`~7.7–8.3 × 10⁻⁵`) and trims non-convergences only modestly (`-8` to `-20` cells), falsifying LICQ-only causality. The remaining five single-circuit bottlenecks sustain an **`$80,389/MWh`** active LMP span (`-$15,563/MWh` at `40852` to `+$64,826/MWh` at `40966`), forcing `+$31,922/h` of interconnection-wide redispatch to claw back the final `1.48 MW` of native load (`94.77 MW` at `V_nat = $5,000` $\to$ `93.28 MW` at `V_nat = $50,000`, pinning Area-13 bus `70134` / `idx 9209` to `V_min = 0.9000` p.u.). Single-cell solver traces are consistent with unregularized Newton steps (`dw = 0`) bouncing on a `dual ~ 7.5 × 10⁻⁵–1.8 × 10⁻⁴` plateau at the `mu = 10⁻⁸` barrier floor until either inertia regularization fires (`dw > 0`) or the `max_iter = 220` budget expires.

---

## 4. The `$44,573/MWh` knife-edge siting paradox & counter-flow rescue

Severing `br 9261` (`40852 <-> 40860`) creates an extreme bipolar LMP gradient across a single 500 kV bus tie (`col = 0`):
- **Upstream side (`40852 / idx 7243`):** $\lambda_P = -\$15{,}563.0/\text{MWh}$, $\lambda_Q = -\$7{,}774.8/\text{Mvarh}$
- **Downstream side (`40860 / idx 7251`):** $\lambda_P = +\$29{,}010.2/\text{MWh}$, $\lambda_Q = +\$6{,}679.1/\text{Mvarh}$

Portfolio baselines (`2,000 MW = 4 × 500 MW` campuses): `high_degree` (`col 1`) places 500 MW each at four top-degree EHV hubs outside Area 9 (`11011`, `26126`, `30399`, `50356`, deg `12–18`); `low_degree` (`col 2`) places 500 MW each at four radial leaf EHV buses (`deg = 1`), one inside Area 9 (`40076`) and three outside (`10198`, `13161`, `23515`).

| Placement (`col` · Bus ID · kV) | Side of `br 9261` | DC `equal` nat / dc (MW) | AC `equal` nat / dc (MW) | AC `r=2` nat / dc (MW) | AC `r=1000` nat / dc (MW) | AC `equal` fuel cost (USD/h) | Conv (`equal`) |
|---|---|---:|---:|---:|---:|---:|---|
| Control (`col 0`, no campus) | — | 62.84 / 0.0 | **93.28** / 0.0 | 93.28 / 0.0 | 93.29 / 0.0 | $2,532,393 | acceptable |
| **`40852` (`col 830`, 500 kV)** | **Upstream (`idx 7243`)** | **0.00** / 0.0 | **0.00** / 0.0 | **0.00** / 0.0 | **0.00** / 0.0 | **$2,500,822** (`-$31.6k/h`) | **strict (58 it)** |
| **`40851` (`col 829`, 765 kV)** | **Upstream (`idx 7242`)** | **0.00** / 0.0 | **0.00** / 0.0 | **0.00** / 0.0 | **0.00** / 0.0 | **$2,511,237** (`-$21.2k/h`) | **strict (69 it)** |
| `40765` (`col 812`, 765 kV) | Upstream 1-hop | 0.00 / 0.0 | 8.78 / 0.0 | 8.78 / 0.0 | 8.78 / 0.0 | $2,530,796 | acceptable |
| `40766` (`col 813`, 500 kV) | Upstream (`br 9150` end) | 4.84 / 0.0 | 34.86 / 0.0 | 34.86 / 0.0 | 34.86 / 0.0 | $2,523,714 | acceptable |
| **`40860` (`col 831`, 500 kV)** | **Downstream (`idx 7251`)** | 351.08 / 0.0 | **438.43** / 0.0 | **93.30 / 500.0** | 93.29 / 500.0 | $2,558,607 (`+$26.2k/h`) | **strict (93 it)** |
| **`40515` (`col 787`, 500 kV)** | **Downstream metro ring** | 339.68 / 0.0 | **447.60** / 0.0 | **93.29 / 500.0** | 93.30 / 500.0 | $2,555,407 (`+$23.0k/h`) | **strict (91 it)** |
| `40805` (`col 819`, 500 kV) | Downstream Area 9 | 301.11 / 0.0 | 362.86 / 0.0 | 138.40 / **404.9** | 93.35 / 500.0 | $2,557,237 | acceptable |
| `high_degree` (`col 1`, 2,000 MW) | Remote (4 campuses) | 64.57 / 0.0 *(nf: 1,500)* | 93.80 / 0.0 | 93.80 / 0.0 | 93.80 / **0.0** | $2,574,395 | acceptable |
| `low_degree` (`col 2`, 2,000 MW) | 1 in Area 9 + 3 remote | 66.79 / 0.0 *(nf: 2,000)* | 95.86 / 0.0 | 95.86 / 0.0 | 93.73 / **500.0** | $2,565,076 | non-conv (`prim=5.7e-6`) |

**Before-and-after signed flows through the binding circuits (`equal`, $r = 1$):** Signed $(P, Q)$ flows below are evaluated at terminal `A` in the stated physical flow direction `A → B` (`+P, +Q` leaves bus `A` into the circuit toward bus `B`; terminal `A` is the binding end on every saturated case), reproduced directly by `scripts/verify_ybus.py`:

| Circuit (Area · kV · flow `A → B`) | $S_{\max}$ (MVA) | Control (`col 0`) $P / Q$ · % | Upstream `40852` (`col 830`) $P / Q$ · % | Upstream `40851` (`col 829`) $P / Q$ · % | Downstream `40860` (`col 831`) $P / Q$ · % | Downstream `40515` (`col 787`) $P / Q$ · % |
|---|---:|---:|---:|---:|---:|---:|
| **`br 9259`** (9 · 500→115 · `40852→40853`) | 970.81 | `+924.3 / +297.0` · **100.0%** | `+894.3 / +361.8` · **99.4%** | `+910.7 / +336.3` · 100.0% | `+932.8 / +269.1` · 100.0% | `+934.3 / +263.6` · 100.0% |
| `br 9262` (9 · 115 · `40853→40966`) | 260.26 | `+256.6 / +43.6` · **100.0%** | `+253.4 / +59.3` · 100.0% | `+252.7 / +62.1` · 100.0% | `+258.7 / +28.2` · 100.0% | `+258.8 / +28.0` · 100.0% |
| `br 8887` (9 · 115 · `40853→40558`) | 202.13 | `+200.7 / +23.8` · **100.0%** | `+194.1 / +33.6` · **97.5%** | `+198.7 / +27.9` · **99.2%** | `+201.3 / +18.4` · 100.0% | `+201.4 / +17.8` · 100.0% |
| **`br 9289–9291`** (9 · 115 · `40883→40958`, ×3 ea.) | 205.24 | `+202.9 / +31.0` · **100.0%** | **`+164.4 / -53.2` · 84.2%** | `+202.2 / +35.1` · 100.0% | `+203.2 / +28.8` · 100.0% | `+203.3 / +28.5` · 100.0% |
| `br 8801` (9 · 115 · `40526→40502`) | 126.40 | `+89.1 / +19.6` · 72.2% | `+76.2 / +12.0` · **61.0%** | `+69.8 / +24.1` · **58.4%** | `+122.2 / +16.0` · **97.5%** | `+125.6 / +14.3` · **100.0%** |
| `br 9860` (10 · 161→115 · `50338→50339`) | 132.03 | `+131.1 / +15.6` · **100.0%** | `+66.1 / -1.3` · **50.1%** | `+119.5 / +8.4` · **90.8%** | `+86.4 / +0.9` · 65.4% | `+91.8 / +2.1` · 69.6% |
| `br 9251–9253` (9 · 765→500 · `40851→40852`, ×3 ea.) | 1,607.00 | `+304.5 / +105.2` · 20.1% | **`+461.2 / +134.1` · 29.9%** | `+300.0 / +118.7` · 20.1% | `+307.3 / +95.9` · 20.0% | `+307.9 / +94.0` · 20.0% |

**Physical mechanism substantiated by the signed flows:**
- **Upstream rescue (`40852`, `40851`):** Sinking 500 MW directly at `40852` pulls `+470 MW` extra down through the three 765/500 kV autotransformers (`br 9251–9253`: `304.5 → 461.2 MW` each) instead of forcing excess EHV power through the 115 kV subtransmission mesh. That relieves `br 9259` (`924.3 → 894.3 MW`, `99.4%`), unloads `br 8887` (`97.5%`), halves `br 9860` (`50.1%`), and drops the triple-parallel `br 9289–9291` corridor from `100.0%` to `84.2%` (`-115.4 MW` total active relief, with reactive flow reversing from `+31.0` to `-53.2 Mvar` per circuit)—eliminating all `93.28 MW` of native shedding and saving `$31,570/h` in fuel. Siting at `40851` (`col 829`) similarly achieves `0.00 MW` shedding while `br 9289–9291` remain `100.0%` binding—yet still converges strictly in `69` iterations (`dual = 3.82 × 10⁻¹⁰`), independently confirming that triple-parallel LICQ alone does not block strict convergence once the `$50,000/MWh` shedding cliff disappears.
- **Downstream deterioration (`40860`, `40515`):** Placing 500 MW downstream of the severed `br 9261` tie keeps all six Area-9 bottlenecks pinned at `100.0%` MVA; the optimizer strips reactive flow out of `br 9259` (`+297.0 → +269.1 / +263.6 Mvar`) and `br 9262` (`+43.6 → +28.2 / +28.0 Mvar`) just to squeeze `+8.5–10.1 MW` of extra active power through `br 9259`, while pushing `br 8801` from `72.2%` to `97.5%` (`40860`) and `100.0%` (`40515`), leaving `438.43 / 447.60 MW` of native load unserved.

---

## 5. Reactive-LMP asymmetry & the VoLL cascade on `state 1137`

Inspecting exact KKT duals on `col = 787` (`40515`) under `equal` ($V_{\text{nat}} = V_{\text{dc}} = \$50{,}000/\text{MWh}$) gives the exact analytical threshold for why downstream campuses remain uncurtailed across `r = 1.0–1.1` and snap to `500 MW` curtailment at `r = 2.0`:
- **115 kV lagging native load (`40575 / idx 6966`, `pf = 0.842`, $Q/P = 0.641$):** $\lambda_P = \$43{,}614.5/\text{MWh}$, $\lambda_Q = +\$9{,}962.1/\text{Mvarh}$ $\implies$ marginal shedding value $\lambda_P + (Q/P)\lambda_Q = \mathbf{\$50{,}000.0/\text{MWh}} \equiv V_{\text{nat}}$.
- **500 kV unity-PF campus (`40515 / idx 6906`, $Q/P = 0$):** $\lambda_P = \$39{,}082.1/\text{MWh}$, $\lambda_Q = +\$9{,}340.6/\text{Mvarh}$ $\implies$ marginal shedding value $= \mathbf{\$39{,}082.1/\text{MWh}} < \$45{,}455/\text{MWh} = V_{\text{dc}}(r=1.1)$.

| Policy | $r$ | Curtailed cols (`dc >= 0.01 MW`) | Areas curtailed | $\sum$ Campus shed (MW) | Max $\Delta$native (MW) |
|---|---:|---:|---|---:|---:|
| `equal` / `r=1.02` / `r=1.1` | 1.0–1.1 | 0 | — | 0.0 | 354.32 |
| **`voll_2`** | **2.0** | **10** | Area 9 (10) | **4,904.9** | **198.53** |
| `voll_5` | 5.0 | 11 | Area 9 (11) | 5,500.0 | 67.21 |
| **`voll_10`** | **10.0** | **20** | Area 9 (16), 11 (2), 16 (2) | **8,282.9** | **44.37** |
| `voll_50` | 50.0 | 30 | Area 9 (26), 11 (2), 16 (2) | 14,443.2 | 9.69 |
| `voll_100` | 100.0 | 34 | Area 9 (30), 11 (2), 16 (2) | 17,000.0 | 3.89 |
| `native_first` (AC) | 1,000.0 | 74 | Area 9 (69), 11 (2), 16 (2), `low_degree` | 34,805.7 | 0.56 |
| `native_first` (DC) | $\infty$ | **955** | All 16 areas | **476,728.7** | 0.00 |

Under `pf = 0.95` lagging (`+164.34 Mvar` per 500 MW campus), two Area-14 345 kV sites (`74192` and `74198`) fail even in the intact `N-0` base case at `V_min = 0.900 p.u.` (`74.12` and `67.89 MW` DC curtailed in `N-0`; `74.27` and `68.06 MW` in `state 1137`), while lagging Area-9 campuses increase total `r = 2` curtailment from `4,905 → 5,168 MW` (`14` sites) and `r = 1,000` curtailment from `34,806 → 36,185 MW` (`87` sites).

---

## Appendix A: Parallel-thermal deduplication ablation (`br 9290, 9291`)

Setting `rate_a_mva = 0` only on duplicate parallel circuits `br 9290` and `br 9291` (keeping `br 9289` enforced at `205.24 MVA` and all three electrical admittances intact; full per-column data in `data/reference_results/state1137_dedup_ablation.csv`):

| Policy | Original (`strict / acc / nc`) | Deduplicated (`strict / acc / nc`) | Dual `p50` (orig $\to$ dedup) | $\sum$ Native shed (orig $\to$ dedup, MW) | $\sum$ Campus shed (orig $\to$ dedup, MW) |
|---|---:|---:|---:|---:|---:|
| `equal` ($r=1$) | `175 / 760 / 96` | `172 / 771 / 88` | `7.52e-5 → 7.68e-5` | `100,229.39 → 100,229.36` | `0.00 → 0.00` |
| `voll_2` ($r=2$) | `164 / 802 / 65` | `156 / 814 / 61` | `7.88e-5 → 8.16e-5` | `96,858.71 → 96,858.63` | `4,904.92 → 4,905.18` |
| `voll_10` ($r=10$) | `165 / 811 / 55` | `179 / 807 / 45` | `7.81e-5 → 7.84e-5` | `96,274.15 → 96,274.06` | `8,282.87 → 8,281.00` |
| `native_first` ($r=1000$) | `171 / 716 / 144` | `152 / 755 / 124` | `8.28e-5 → 8.27e-5` | `95,914.44 → 95,913.37` | `34,805.93 → 34,835.31` |

1. **Exact physical equivalence:** Aggregate native shedding matches within `<= 0.001%`, and independent complex-`Ybus` checks against the unmodified network confirm `0.0 MVA` violation on all three parallel circuits (`205.240 / 205.240 MVA` each).
2. **Falsification of LICQ-only causality:** Non-convergences drop only modestly (`-8` to `-20` cells), median dual residuals stay flat (`~7.7–8.3 × 10⁻⁵`), and the `(orig → dedup)` transition is nearly statistically independent (`11/96` overlap on `equal` vs. `8.2` random expectation; `2/55` on `voll_10` vs. `2.4` expected). Single-cell traces show `dw = 0` bouncing at the `mu = 10⁻⁸` barrier floor until either inertia regularization fires (on `col = 466`, `dw = 0.13` at iter `155` collapses `prim` `2.68 × 10⁻⁴ → 4.14 × 10⁻¹⁰` and `dual` `6.01 × 10⁻³ → 5.56 × 10⁻⁷` in one step) or `max_iter = 220` expires (`median iters = 219`).

---

## Appendix B: Independent external OPF cross-validation (`PowerModels.jl v0.21.7 + Ipopt 3.14 / MUMPS`)

All six headline cases in `data/cases/*.m` were solved from scratch with unmodified `PowerModels.build_opf` (`ACPPowerModel`) + `Ipopt 3.14` (`MUMPS`, `tol = 10⁻⁶`, `max_iter = 800`; `scripts/solve_powermodels.jl`, reference outputs in `data/reference_results/ipopt_reference_results.json`):

| Case (`state 1137`) | Ipopt Status (iters · time) | Reference `nat / dc` (MW) | **Ipopt `nat / dc` (MW)** | Rel. Total Obj $\Delta$ | Rel. Fuel $\Delta$ | Max $\|\Delta P\|$ / $\|\Delta Q\|$ on binding circuits |
|---|---|---:|---:|---:|---:|---:|
| `40852` (up 500 kV, pure inelastic) | `LOCALLY_SOLVED` (`169` · `62.1 s`) | `0.0000 / 0.0` | **`0.0000 / 0.0`** | `7.44 × 10⁻¹⁰` | `7.44 × 10⁻¹⁰` | `0.093 MW / 0.251 Mvar` |
| `40851` (up 765 kV, pure inelastic) | `LOCALLY_SOLVED` (`191` · `69.3 s`) | `0.0000 / 0.0` | **`0.0000 / 0.0`** | `1.03 × 10⁻⁸` | `1.03 × 10⁻⁸` | `0.050 MW / 0.041 Mvar` |
| Control (`col 0`, elastic `r = 1`) | `LOCALLY_SOLVED` (`439` · `150.4 s`) | `93.2844 / 0.0` | **`93.2799 / 0.0`** | `3.33 × 10⁻⁵` | `6.11 × 10⁻⁶` | `0.017 MW / 0.053 Mvar` |
| `40860` (dn 500 kV, elastic `r = 1`) | `LOCALLY_SOLVED` (`292` · `92.8 s`) | `438.4319 / 0.0` | **`438.4273 / 0.0`** | `9.72 × 10⁻⁶` | `1.77 × 10⁻⁶` | `0.005 MW / 0.004 Mvar` |
| `40515` (dn ring, elastic `r = 1`) | `LOCALLY_SOLVED` (`261` · `85.2 s`) | `447.6006 / 0.0` | **`447.5960 / 0.0`** | `9.54 × 10⁻⁶` | `3.25 × 10⁻⁶` | `0.001 MW / 0.001 Mvar` |
| `40860` (dn 500 kV, elastic `r = 2`) | `LOCALLY_SOLVED` (`296` · `103.3 s`) | `93.3014 / 500.0` | **`93.2799 / 500.0`** | `2.44 × 10⁻⁵` | `2.35 × 10⁻⁴` | `0.036 MW / 0.109 Mvar` |

Ipopt independently reproduces every headline shedding, fuel-cost, and signed branch-flow result, collapses the `0.01–0.07 MW` wobble between `col = 0` and fully curtailed `40860 (r = 2)` to the exact same `93.2799 MW` / `$2,532,377.14/h` optimum, and itself requires `261–439` iterations on `state 1137`'s elastic AC-OPF—corroborating why `state 1137` was the sole `max_iter = 220` outlier across the 10k benchmark.
