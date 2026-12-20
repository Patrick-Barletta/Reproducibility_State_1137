#!/usr/bin/env julia
# Independent PowerModels.jl (ACPPowerModel) + Ipopt (MUMPS) KKT dual (LMP)
# cross-check for ACTIVSg10k State 1137:
#   1. st1137_ctrl_elastic.m           (V_nat = 50,000 -> L01-L05, L07, L09, P01, P04)
#   2. st1137_ctrl_elastic.m @ V=5000  (V_nat =  5,000 -> L06, L08, N04, N05)
#   3. st1137_40515_elastic_r1.m       (V_nat = 50,000 -> V02-V08)
#   4. st1137_40860_elastic_r1.m       (V_nat = 50,000 -> V09)
#
# Usage:
#   julia --project=scripts scripts/solve_ipopt_duals.jl [output_dir]
# Defaults to writing *.ipopt_duals.json into output_ipopt_duals/ relative to the package root.

using PowerModels
using Ipopt
using JuMP
using JSON

PowerModels.silence()

const PKG_ROOT  = normpath(joinpath(@__DIR__, ".."))
const CASES_DIR = joinpath(PKG_ROOT, "data", "cases")
const OUT_DIR   = length(ARGS) >= 1 ? abspath(ARGS[1]) : joinpath(PKG_ROOT, "output_ipopt_duals")
mkpath(OUT_DIR)

function solve_with_duals(tag::String, case_file::String; override_vnat::Union{Nothing, Float64}=nothing)
    m_path = joinpath(CASES_DIR, case_file)
    meta_path = replace(m_path, r"\.m$" => ".meta.json")
    meta = JSON.parsefile(meta_path)
    n_real = Int(meta["n_real_gen"])
    pf_list = meta["pf_constraints"]

    println("\n============================================================")
    println("IPOPT DUALS: ", tag, " (", case_file, ", override_vnat=", override_vnat, ")")
    println("============================================================")
    flush(stdout)

    t0 = time()
    data = PowerModels.parse_file(m_path)
    base_mva = Float64(data["baseMVA"])

    if override_vnat !== nothing
        # Elastic native shedding dummy gens have gid > n_real and linear cost c1 = V_nat * baseMVA (per p.u.)
        n_mod = 0
        for item in pf_list
            gid = Int(item[1])
            kind = String(item[3])
            g_str = string(gid)
            if kind == "nat" && haskey(data["gen"], g_str)
                c = data["gen"][g_str]["cost"]
                if length(c) == 3
                    data["gen"][g_str]["cost"] = [0.0, override_vnat * base_mva, 0.0]
                elseif length(c) == 2
                    data["gen"][g_str]["cost"] = [override_vnat * base_mva, 0.0]
                end
                n_mod += 1
            end
        end
        println("Modified V_nat to ", override_vnat, " USD/MWh on ", n_mod, " elastic shedding generators.")
    end

    pm = PowerModels.instantiate_model(
        data,
        PowerModels.ACPPowerModel,
        PowerModels.build_opf;
        setting = Dict("output" => Dict("branch_flows" => true, "duals" => true)),
    )

    if !isempty(pf_list)
        pg_var = PowerModels.var(pm, :pg)
        qg_var = PowerModels.var(pm, :qg)
        pg_keys = Set(axes(pg_var, 1))
        qg_keys = Set(axes(qg_var, 1))
        for item in pf_list
            gid = Int(item[1])
            ratio = Float64(item[2])
            kind = String(item[3])
            if kind == "nat" && (gid in pg_keys) && (gid in qg_keys)
                JuMP.@constraint(pm.model, qg_var[gid] == ratio * pg_var[gid])
            end
        end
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

    # Extract bus active & reactive KCL duals ($/MWh and $/Mvarh)
    nb = length(data["bus"])
    lam_p = zeros(Float64, nb)
    lam_q = zeros(Float64, nb)
    has_pm_duals = false
    for (b_str, b_sol) in buses_sol
        bi = parse(Int, b_str)
        if haskey(b_sol, "lam_kcl_r")
            has_pm_duals = true
            lam_p[bi] = -Float64(b_sol["lam_kcl_r"]) / base_mva
            lam_q[bi] = -Float64(b_sol["lam_kcl_i"]) / base_mva
        end
    end
    if !has_pm_duals
        for bi in 1:nb
            cp = PowerModels.con(pm, :kcl_p, bi)
            cq = PowerModels.con(pm, :kcl_q, bi)
            lam_p[bi] = -JuMP.dual(cp) / base_mva
            lam_q[bi] = -JuMP.dual(cq) / base_mva
        end
    end

    # Verify sign convention against interior real generators (marginal cost vs lam_p[bus])
    fuel_cost = 0.0
    mc_diffs_pos = Float64[]
    mc_diffs_neg = Float64[]
    for (g_str, g_data) in data["gen"]
        gid = Int(g_data["index"])
        if gid <= n_real && g_data["gen_status"] == 1 && haskey(gens_sol, g_str)
            pg_pu = Float64(gens_sol[g_str]["pg"])
            pmin_pu = Float64(g_data["pmin"])
            pmax_pu = Float64(g_data["pmax"])
            c = g_data["cost"]
            c2, c1, c0 = length(c) == 3 ? (Float64(c[1]), Float64(c[2]), Float64(c[3])) :
                         length(c) == 2 ? (0.0, Float64(c[1]), Float64(c[2])) : (0.0, 0.0, 0.0)
            fuel_cost += c2 * pg_pu^2 + c1 * pg_pu + c0
            if (pmax_pu - pmin_pu) > 1e-3 && pg_pu > pmin_pu + 1e-3 && pg_pu < pmax_pu - 1e-3
                mc = (2.0 * c2 * pg_pu + c1) / base_mva
                bi = Int(g_data["gen_bus"])
                push!(mc_diffs_pos, abs(mc - lam_p[bi]))
                push!(mc_diffs_neg, abs(mc + lam_p[bi]))
            end
        end
    end
    med_pos = isempty(mc_diffs_pos) ? NaN : sort(mc_diffs_pos)[cld(length(mc_diffs_pos), 2)]
    med_neg = isempty(mc_diffs_neg) ? NaN : sort(mc_diffs_neg)[cld(length(mc_diffs_neg), 2)]
    println("Sign check on ", length(mc_diffs_pos), " interior gens: med|mc - lam_p|=", round(med_pos, sigdigits=4),
            " vs med|mc + lam_p|=", round(med_neg, sigdigits=4))
    if med_neg < med_pos
        println("Flipping dual sign to match positive marginal cost convention!")
        lam_p .= -lam_p
        lam_q .= -lam_q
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

    println("RESULT ", tag, ": status=", status, " solve_s=", round(Float64(res["solve_time"]), digits=2),
            " fuel=", round(fuel_cost, digits=2), " obj=", round(obj, digits=2),
            " nat=", round(nat_mw, digits=4), " dc=", round(dc_mw, digits=4))
    flush(stdout)

    out = Dict(
        "tag" => tag,
        "case" => case_file,
        "override_vnat" => override_vnat,
        "status" => status,
        "solve_time_s" => Float64(res["solve_time"]),
        "total_time_s" => dt,
        "total_obj_usd_h" => obj,
        "fuel_cost_usd_h" => fuel_cost,
        "nat_mw" => nat_mw,
        "dc_mw" => dc_mw,
        "lam_p_usd_mwh" => lam_p,
        "lam_q_usd_mvarh" => lam_q,
    )
    out_json = joinpath(OUT_DIR, tag * ".ipopt_duals.json")
    open(out_json, "w") do io
        JSON.print(io, out)
    end
    return out
end

solve_with_duals("st1137_ctrl_vnat50000", "st1137_ctrl_elastic.m")
solve_with_duals("st1137_ctrl_vnat5000",  "st1137_ctrl_elastic.m"; override_vnat=5000.0)
solve_with_duals("st1137_40515_r1",       "st1137_40515_elastic_r1.m")
solve_with_duals("st1137_40860_r1",       "st1137_40860_elastic_r1.m")
println("\nALL 4 IPOPT DUAL RUNS COMPLETE. Outputs in: ", OUT_DIR)
