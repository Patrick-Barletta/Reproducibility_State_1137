#!/usr/bin/env julia
# Control tests for ACTIVSg10k State 1137, solved with PowerModels.jl (ACPPowerModel) + Ipopt.
#
# This is scripts/solve_powermodels.jl with two additions:
#   1. Test T2 swaps the apparent-power branch limits for active-power limits
#      (|p| <= rate_a at both ends, the MATPOWER opf.flow_lim = 'P' convention).
#   2. A campus shedding generator with a non-zero ratio in the .meta.json gets the same
#      constant-power-factor coupling as native load (needed for the 0.95-lagging campus in T4b).
#
# Usage (after `python3 scripts/make_control_cases.py`):
#   julia --project=scripts scripts/solve_controls.jl            # all seven runs
#   julia --project=scripts scripts/solve_controls.jl T1a T2     # selected runs
#
# Outputs: output_controls/<tag>.ipopt.json and a summary table on stdout.

using PowerModels
using Ipopt
using JuMP
using JSON

PowerModels.silence()

const ROOT = dirname(@__DIR__)
const CASES_DIR = joinpath(ROOT, "data", "cases")
const CONTROLS_DIR = joinpath(ROOT, "data", "controls")
const OUT_DIR = joinpath(ROOT, "output_controls")
mkpath(OUT_DIR)

# tag, directory, case file, branch-limit convention
const TESTS = [
    ("T1a", CONTROLS_DIR, "T1a_ctrl_pmin0.m",          :apparent),
    ("T1b", CONTROLS_DIR, "T1b_40860_r1_pmin0.m",      :apparent),
    ("T2",  CASES_DIR,    "st1137_ctrl_elastic.m",     :active),
    ("T3",  CONTROLS_DIR, "T3_ctrl_mask_9150_9261.m",  :apparent),
    ("T4a", CONTROLS_DIR, "T4a_40515_r1p25.m",         :apparent),
    ("T4b", CONTROLS_DIR, "T4b_40515_r1p25_pf095.m",   :apparent),
    ("T4c", CONTROLS_DIR, "T4c_40515_r1p30.m",         :apparent),
    ("T5",  CONTROLS_DIR, "T1a_ctrl_pmin0.m",          :active),
]

# PowerModels.build_opf with the apparent-power thermal limits left out.
function build_opf_no_thermal(pm::PowerModels.AbstractPowerModel)
    PowerModels.variable_bus_voltage(pm)
    PowerModels.variable_gen_power(pm)
    PowerModels.variable_branch_power(pm)
    PowerModels.variable_dcline_power(pm)

    PowerModels.objective_min_fuel_and_flow_cost(pm)

    PowerModels.constraint_model_voltage(pm)

    for i in PowerModels.ids(pm, :ref_buses)
        PowerModels.constraint_theta_ref(pm, i)
    end

    for i in PowerModels.ids(pm, :bus)
        PowerModels.constraint_power_balance(pm, i)
    end

    for i in PowerModels.ids(pm, :branch)
        PowerModels.constraint_ohms_yt_from(pm, i)
        PowerModels.constraint_ohms_yt_to(pm, i)
        PowerModels.constraint_voltage_angle_difference(pm, i)
        # constraint_thermal_limit_from / constraint_thermal_limit_to are omitted on purpose
    end

    for i in PowerModels.ids(pm, :dcline)
        PowerModels.constraint_dcline_power_losses(pm, i)
    end
end

# Limit active power only: |p| <= rate_a at both ends of every rated branch, no limit on q.
function apply_active_only_limits!(pm)
    p = PowerModels.var(pm, :p)
    q = PowerModels.var(pm, :q)
    n_limited = 0
    for arc in PowerModels.ref(pm, :arcs)
        l = arc[1]
        branch = PowerModels.ref(pm, :branch, l)
        JuMP.has_lower_bound(q[arc]) && JuMP.delete_lower_bound(q[arc])
        JuMP.has_upper_bound(q[arc]) && JuMP.delete_upper_bound(q[arc])
        if haskey(branch, "rate_a")
            JuMP.set_lower_bound(p[arc], -branch["rate_a"])
            JuMP.set_upper_bound(p[arc], branch["rate_a"])
            n_limited += 1
        end
    end
    return n_limited
end

function solve_case(tag::String, dir::String, case_file::String, limits::Symbol)
    m_path = joinpath(dir, case_file)
    meta_path = replace(m_path, r"\.m$" => ".meta.json")
    isfile(m_path) || error("Missing $(m_path). Run `python3 scripts/make_control_cases.py` first.")
    meta = JSON.parsefile(meta_path)
    n_real = Int(meta["n_real_gen"])
    pf_list = meta["pf_constraints"]

    println("\n============================================================")
    println("SOLVING ", tag, ": ", case_file, "  (branch limits: ", limits, ")")
    println("============================================================")
    flush(stdout)

    t0 = time()
    data = PowerModels.parse_file(m_path)
    base_mva = Float64(data["baseMVA"])

    build_fn = limits == :active ? build_opf_no_thermal : PowerModels.build_opf
    pm = PowerModels.instantiate_model(
        data,
        PowerModels.ACPPowerModel,
        build_fn;
        setting = Dict("output" => Dict("branch_flows" => true)),
    )

    if limits == :active
        n_limited = apply_active_only_limits!(pm)
        println("Active-power limits set on ", n_limited, " branch ends; apparent-power limits removed.")
    end

    pg_var = PowerModels.var(pm, :pg)
    qg_var = PowerModels.var(pm, :qg)
    pg_keys = Set(axes(pg_var, 1))
    qg_keys = Set(axes(qg_var, 1))
    n_added = 0
    for item in pf_list
        gid = Int(item[1])
        ratio = Float64(item[2])
        kind = String(item[3])
        # native load always; a campus only when it has a non-unity power factor
        if (kind == "nat" || ratio != 0.0) && (gid in pg_keys) && (gid in qg_keys)
            JuMP.@constraint(pm.model, qg_var[gid] == ratio * pg_var[gid])
            n_added += 1
        end
    end
    println("Added ", n_added, " constant-PF elastic shedding equality constraints.")

    opt = optimizer_with_attributes(
        Ipopt.Optimizer,
        "tol" => 1e-6,
        "acceptable_tol" => 1e-4,
        "max_iter" => 800,
        "print_level" => 3,
    )
    res = PowerModels.optimize_model!(pm, optimizer = opt)
    dt = time() - t0

    status = string(res["termination_status"])
    obj = Float64(res["objective"])
    sol = res["solution"]
    gens_sol = get(sol, "gen", Dict())
    buses_sol = get(sol, "bus", Dict())
    brs_sol = get(sol, "branch", Dict())

    fuel_cost = 0.0
    for (g_str, g_data) in data["gen"]
        gid = Int(g_data["index"])
        if gid <= n_real && g_data["gen_status"] == 1 && haskey(gens_sol, g_str)
            pg_pu = Float64(gens_sol[g_str]["pg"])
            cost_arr = g_data["cost"]
            if length(cost_arr) == 3
                fuel_cost += Float64(cost_arr[1]) * pg_pu^2 + Float64(cost_arr[2]) * pg_pu + Float64(cost_arr[3])
            elseif length(cost_arr) == 2
                fuel_cost += Float64(cost_arr[1]) * pg_pu + Float64(cost_arr[2])
            elseif length(cost_arr) == 1
                fuel_cost += Float64(cost_arr[1])
            end
        end
    end

    nat_mw = 0.0
    dc_mw = 0.0
    for item in pf_list
        gid = Int(item[1])
        kind = String(item[3])
        g_str = string(gid)
        if haskey(gens_sol, g_str)
            p_mw = Float64(gens_sol[g_str]["pg"]) * base_mva
            if kind == "nat"
                nat_mw += p_mw
            else
                dc_mw += p_mw
            end
        end
    end

    vms = [Float64(b["vm"]) for (_, b) in buses_sol]
    key_brs_0 = [9259, 9262, 8887, 9289, 9290, 9291, 8801, 9860, 9251]
    flows = Dict{String, Any}()
    for idx0 in key_brs_0
        b_str = string(idx0 + 1)
        if haskey(brs_sol, b_str)
            bf = brs_sol[b_str]
            pf = Float64(bf["pf"]) * base_mva
            qf = Float64(bf["qf"]) * base_mva
            pt = Float64(bf["pt"]) * base_mva
            qt = Float64(bf["qt"]) * base_mva
            rate_a = Float64(get(data["branch"][b_str], "rate_a", 0.0)) * base_mva
            pct_mva = rate_a > 0 ? 100.0 * max(hypot(pf, qf), hypot(pt, qt)) / rate_a : 0.0
            pct_mw = rate_a > 0 ? 100.0 * max(abs(pf), abs(pt)) / rate_a : 0.0
            flows[string(idx0)] = Dict(
                "pf_mw" => pf, "qf_mvar" => qf,
                "pt_mw" => pt, "qt_mvar" => qt,
                "rate_a" => rate_a, "pct_mva" => pct_mva, "pct_mw" => pct_mw,
            )
        end
    end

    println("RESULT ", tag, ": status=", status,
            " solve_s=", round(Float64(res["solve_time"]), digits=2),
            " fuel_cost=", round(fuel_cost, digits=2),
            " total_obj=", round(obj, digits=2),
            " nat_mw=", round(nat_mw, digits=4),
            " dc_mw=", round(dc_mw, digits=4),
            " V=[", round(minimum(vms), digits=4), ",", round(maximum(vms), digits=4), "]")
    flush(stdout)

    out = Dict(
        "tag" => tag,
        "case" => case_file,
        "branch_limits" => string(limits),
        "status" => status,
        "solve_time_s" => Float64(res["solve_time"]),
        "total_time_s" => dt,
        "total_obj_usd_h" => obj,
        "fuel_cost_usd_h" => fuel_cost,
        "nat_mw" => nat_mw,
        "dc_mw" => dc_mw,
        "min_vm_pu" => minimum(vms),
        "max_vm_pu" => maximum(vms),
        "flows" => flows,
    )
    open(joinpath(OUT_DIR, tag * ".ipopt.json"), "w") do io
        JSON.print(io, out, 2)
    end
    return out
end

selected = isempty(ARGS) ? TESTS : [t for t in TESTS if t[1] in ARGS]
isempty(selected) && error("No test matches $(ARGS). Valid tags: $(join([t[1] for t in TESTS], ", "))")

results = [solve_case(t...) for t in selected]

println("\n============================================================")
println("SUMMARY (reference: control 93.28 MW native shed; 40860 r=1 438.43 MW; 40515 r=1 447.60 MW)")
println("============================================================")
for r in results
    println(rpad(r["tag"], 5), rpad(r["status"], 18),
            " native shed ", lpad(string(round(r["nat_mw"], digits=2)), 9), " MW",
            "   campus shed ", lpad(string(round(r["dc_mw"], digits=2)), 8), " MW",
            "   fuel ", round(r["fuel_cost_usd_h"], digits=2), " USD/h")
end
println("\nCompare each line against the prediction and decision rule in CONTROLS.md.")
