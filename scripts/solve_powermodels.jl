#!/usr/bin/env julia
# Standalone external AC-OPF cross-validation of ACTIVSg10k State 1137
# using unmodified PowerModels.jl (ACPPowerModel) + Ipopt (MUMPS).
#
# Usage:
#   julia --project=scripts scripts/solve_powermodels.jl
#   julia --project=scripts scripts/solve_powermodels.jl st1137_40852_inelastic.m

using PowerModels
using Ipopt
using JuMP
using JSON

PowerModels.silence()

const ROOT = dirname(@__DIR__)
const CASES_DIR = joinpath(ROOT, "data", "cases")
const OUT_DIR = joinpath(ROOT, "output_ipopt")
mkpath(OUT_DIR)

function solve_case(case_file::String)
    m_path = joinpath(CASES_DIR, case_file)
    meta_path = replace(m_path, r"\.m$" => ".meta.json")
    meta = JSON.parsefile(meta_path)
    n_real = Int(meta["n_real_gen"])
    pf_list = meta["pf_constraints"]

    println("\n============================================================")
    println("SOLVING: ", case_file)
    println("============================================================")
    flush(stdout)

    t0 = time()
    data = PowerModels.parse_file(m_path)
    base_mva = Float64(data["baseMVA"])

    pm = PowerModels.instantiate_model(
        data,
        PowerModels.ACPPowerModel,
        PowerModels.build_opf;
        setting = Dict("output" => Dict("branch_flows" => true)),
    )

    if !isempty(pf_list)
        pg_var = PowerModels.var(pm, :pg)
        qg_var = PowerModels.var(pm, :qg)
        pg_keys = Set(axes(pg_var, 1))
        qg_keys = Set(axes(qg_var, 1))
        n_added = 0
        for item in pf_list
            gid = Int(item[1])
            ratio = Float64(item[2])
            kind = String(item[3])
            if kind == "nat" && (gid in pg_keys) && (gid in qg_keys)
                JuMP.@constraint(pm.model, qg_var[gid] == ratio * pg_var[gid])
                n_added += 1
            end
        end
        println("Added ", n_added, " constant-PF elastic shedding equality constraints.")
    end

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
            pct = rate_a > 0 ? 100.0 * max(hypot(pf, qf), hypot(pt, qt)) / rate_a : 0.0
            flows[string(idx0)] = Dict(
                "pf_mw" => pf, "qf_mvar" => qf,
                "pt_mw" => pt, "qt_mvar" => qt,
                "rate_a" => rate_a, "pct" => pct,
            )
        end
    end

    println("RESULT ", case_file, ": status=", status,
            " solve_s=", round(Float64(res["solve_time"]), digits=2),
            " fuel_cost=", round(fuel_cost, digits=2),
            " total_obj=", round(obj, digits=2),
            " nat_mw=", round(nat_mw, digits=4),
            " dc_mw=", round(dc_mw, digits=4),
            " V=[", round(minimum(vms), digits=4), ",", round(maximum(vms), digits=4), "]")
    flush(stdout)

    out = Dict(
        "case" => case_file,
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
    out_json = joinpath(OUT_DIR, replace(case_file, r"\.m$" => ".ipopt.json"))
    open(out_json, "w") do io
        JSON.print(io, out, 2)
    end
    return out
end

cases = isempty(ARGS) ? [
    "st1137_40852_inelastic.m",
    "st1137_40851_inelastic.m",
    "st1137_ctrl_elastic.m",
    "st1137_40860_elastic_r1.m",
    "st1137_40515_elastic_r1.m",
    "st1137_40860_elastic_r2.m",
] : ARGS

for c in cases
    solve_case(c)
end
println("\nALL POWERMODELS.JL + IPOPT RUNS COMPLETE.")
