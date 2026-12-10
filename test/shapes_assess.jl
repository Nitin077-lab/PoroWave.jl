# Shapes S4: assessment of the dynamic campaign against the declared protocol (no FE solve).
# Default lining observer for general walls: Barlow-point recovery `Nr`, `Mr` and recovered wall hoop stress `hoop_r`
# (protocol addendum 4); the direct sections `N`, `M`, the linear Barlow recovery `Nb`, `Mb` and the direct wall hoop
# stress `hoop` are reported as diagnostics. E&H uses every completed level of a case (addendum 4: (d) with six levels).
include(joinpath(@__DIR__, "shapes_common.jl"))

const LEVELS_ALL = (0.8, 1.0, 1.25, 1.6, 2.0, 2.5)
dynfile(key, rho) = joinpath(RESULTS, "dynamic", "$(key)_$(rho).json")
dynload(key, rho) = (f = dynfile(key, rho); isfile(f) ? JSON3.read(read(f, String)) : nothing)
levels_of(key) = [rho for rho in LEVELS_ALL if isfile(dynfile(key, rho))]
cvec(v) = [complex(z[1], z[2]) for z in v]

"E&H on |q| peaks and at every curvature jump over the levels `lv` (default: all completed levels)."
function eh_case(key; qs=("Nr", "Mr", "p", "hoop_r", "N", "M", "Nb", "Mb", "hoop"), lv=levels_of(key))
    length(lv) >= 4 || return nothing
    rows = [dynload(key, rho) for rho in lv]; any(isnothing, rows) && return nothing
    qs = Tuple(q for q in qs if all(r -> haskey(r, Symbol(q)), rows))
    h = [lv[end] / rho for rho in lv]
    out = Dict{String,Any}("levels" => lv, "elements" => [r.elements for r in rows], "h_rel" => h,
        "solve_s" => [r.solve_s for r in rows], "timings" => [r.timings for r in rows])
    for q in qs
        vals = [abs.(cvec(r[Symbol(q)])) for r in rows]; pk = maximum.(vals)
        all(==(0), pk) && (out["peak_$q"] = (; U_rel=0.0, p=NaN, note="identically zero (free-draining wall)"); out["max_joins_U_over_peak_$q"] = 0.0; continue)
        U = P.grid_uncertainty(h, pk); out["peak_$q"] = U
        i = argmax(vals[end]); out["peak_$(q)_station"] = (; s=rows[end].s[i], x=rows[end].x_mid[i], y=rows[end].y_mid[i])
        js = []
        for sj in rows[end].joins
            k = [argmin(abs.(collect(r.s) .- sj)) for r in rows]
            v = [vals[l][k[l]] for l in eachindex(rows)]
            u = P.grid_uncertainty(h, v); push!(js, merge(u, (; s=sj, U_over_peak=u.U / pk[end])))
        end
        out["joins_$q"] = js
        out["max_joins_U_over_peak_$q"] = isempty(js) ? 0.0 : maximum(j.U_over_peak for j in js)
        out["max_change_two_finest_over_peak_$q"] = maximum(abs.(vals[end] .- vals[end-1])) / pk[end]
        out["peak_change_two_finest_rel_$q"] = abs(pk[end] - pk[end-1]) / pk[end]
    end
    out
end

function protocol_pass(e; qs=("Nr", "Mr", "p"), peak_tol=1e-2, join_tol=2e-2)
    all(e["peak_$q"].U_rel <= peak_tol && e["max_joins_U_over_peak_$q"] <= join_tol for q in qs)
end

function report_line(key, e, qs)
    println(key, " levels ", e["levels"], ": U_rel peaks ", [q => round(100e["peak_$q"].U_rel; sigdigits=3) for q in qs], " % p_obs ",
        [q => round(e["peak_$q"].p; sigdigits=3) for q in qs], " Fs ", [q => e["peak_$q"].Fs for q in qs], " joins U/peak % ",
        [q => round(100e["max_joins_U_over_peak_$q"]; sigdigits=3) for q in qs]); flush(stdout)
end

function assess()
    V = Dict{String,Any}()
    for key in ("hs_sv", "hs_ray", "ci_sv", "rr05_sv", "hs_kd3_imp", "hs_kd3_drn", "ci_sv_fp", "hs_sv_fp")
        e = eh_case(key); e === nothing && (println("missing ", key); continue)
        haskey(e, "peak_Nr") || (println("no recovered observer in ", key); continue)
        e["pass"] = protocol_pass(e); e["pass_direct"] = protocol_pass(e; qs=("N", "M", "p")); e["pass_barlow_linear"] = protocol_pass(e; qs=("Nb", "Mb", "p"))
        report_line(key, e, ("Nr", "Mr", "p", "N", "M", "Nb", "Mb"))
        if length(e["levels"]) > 4                     # the declared four levels, for comparison (not the verdict)
            e4 = eh_case(key; lv=collect(LEVELS_DYN)); e4["pass"] = protocol_pass(e4); e["four_levels"] = e4
            report_line(key * " (4 levels)", e4, ("Nr", "Mr", "p"))
        end
        V[key] = e
    end
    # (c) circle: c1 on the generator mesh, c2 general path (rho = 1.6, addendum 1) against the generator mesh
    g = dynload("ci_gen", 1.0); c = dynload("ci_sv", LEVELS_DYN[end])
    if g !== nothing && haskey(g.default_observer, :rec_N)
        d = g.default_observer; th = collect(d.theta); Nth = g.Nw
        k = [round(Int, mod(t + pi / 4, 2pi) * Nth / pi) for t in th]; mid = isodd.(k)
        rn = cvec(d.N); rm = cvec(d.M)
        dif(a, b, sel) = maximum(abs.(cvec(a)[sel] .- b[sel])) / maximum(abs, b)
        allsel = trues(length(th))
        c1 = Dict{String,Any}()
        for (tag, qn, qm) in (("recovered", :rec_N, :rec_M), ("direct", :beam_N, :beam_M), ("barlow_linear", :barlow_N, :barlow_M))
            c1[tag] = (; N_mid=dif(d[qn], rn, mid), M_mid=dif(d[qm], rm, mid), N_all=dif(d[qn], rn, allsel), M_all=dif(d[qm], rm, allsel))
        end
        c1["pass"] = c1["recovered"].N_mid <= 1e-3 && c1["recovered"].M_mid <= 1e-3
        c1["pass_direct"] = c1["direct"].N_mid <= 1e-3 && c1["direct"].M_mid <= 1e-3
        c1["stations_mid"] = count(mid); c1["stations_all"] = length(th); c1["generator_Nth"] = Nth
        V["c1"] = c1; println("(c1) ", c1); flush(stdout)
        if c !== nothing && haskey(c, :Nr)
            c2 = Dict{String,Any}()
            for q in ("Nr", "Mr", "hoop_r", "p", "N", "M", "hoop", "Nb", "Mb")
                haskey(c, Symbol(q)) && haskey(g, Symbol(q)) || continue
                a = cvec(c[Symbol(q)]); b = cvec(g[Symbol(q)]); c2[q] = maximum(abs.(a .- b)) / maximum(abs, b)
            end
            V["c2"] = (; diff_over_peak=c2, pass=all(c2[q] <= 1e-3 for q in ("Nr", "Mr", "hoop_r", "p")),
                pass_direct=all(c2[q] <= 1e-3 for q in ("N", "M", "hoop", "p")), generator_elements=g.elements, general_elements=c.elements,
                general_level=LEVELS_DYN[end])
            println("(c2) ", V["c2"]); flush(stdout)
        end
    end
    # demonstration: horseshoe against circle at the declared finest level (rho = 1.6) and the horseshoe at its finest level
    demo = Dict{String,Any}()
    for (nm, key, rho) in (("horseshoe", "hs_sv", LEVELS_DYN[end]), ("circle", "ci_sv", LEVELS_DYN[end]), ("horseshoe_finest", "hs_sv", maximum(levels_of("hs_sv"); init=0.0)))
        r = dynload(key, rho); (r === nothing || !haskey(r, :Nr)) && continue
        N = abs.(cvec(r.Nr)); M = abs.(cvec(r.Mr)); pw = abs.(cvec(r.p))
        iN = argmax(N); iM = argmax(M); ip = argmax(pw)
        demo[nm] = (; rho, N_peak=N[iN], N_at=(r.x_mid[iN], r.y_mid[iN]), N_at_s_over_L=r.s[iN] / r.perimeter, M_peak=M[iM], M_at=(r.x_mid[iM], r.y_mid[iM]),
            M_at_s_over_L=r.s[iM] / r.perimeter, p_peak=pw[ip], p_at_s_over_L=r.s[ip] / r.perimeter, p_at=(P.path_eval(P.opening_path(opening_nt(nm == "circle" ? circle_geometry() : horseshoe_geometry())), r.s[ip]).x...,),
            s=r.s, s_over_L=collect(r.s) ./ r.perimeter, N=N, M=M, p=pw, x=r.x_mid, y=r.y_mid, perimeter=r.perimeter, area=r.area)
    end
    if haskey(demo, "horseshoe") && haskey(demo, "circle")
        demo["ratio"] = (; N=demo["horseshoe"].N_peak / demo["circle"].N_peak, M=demo["horseshoe"].M_peak / demo["circle"].M_peak, p=demo["horseshoe"].p_peak / demo["circle"].p_peak)
        V["demonstration"] = demo; println("demo ratios ", demo["ratio"], " horseshoe ", (demo["horseshoe"].N_peak, demo["horseshoe"].M_peak, demo["horseshoe"].p_peak),
            " circle ", (demo["circle"].N_peak, demo["circle"].M_peak, demo["circle"].p_peak))
    end
    save_result("S4_dynamic_assessment", V)
end
assess()
