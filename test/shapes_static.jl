# Shapes S2 (static): (a) Inglis ellipse; (b) PoroWave side of the independent lined comparison; diagnosis of
# the rounded rectangle (graded versus ungraded wall families) and the fillet-ratio sweep. Static load path
# (StaticVerificationProblem), Gmsh meshes from scripts/gmsh_general_openings.py, four levels each.
# SHAPES_STATIC = inglis | independent | diagnosis | sweep (comma separated).
include(joinpath(@__DIR__, "shapes_common.jl"))
include(joinpath(@__DIR__, "reference", "inglis_independent.jl"))

const SOIL_G = 1e7
const SOIL_NU = 0.3
const LINER_E = 100 * 2SOIL_G * (1 + SOIL_NU)
const S0 = 1e5                                     # far-field stress scale [Pa]
const LOADS = Dict("shear" => (0.0, 0.0, S0), "uniaxial" => (0.0, -S0, 0.0))

"Uniform stations (n per perimeter) plus the curvature jumps."
function campaign_stations(path; n=720)
    s = collect(range(0, path.L; length=n + 1)[1:end-1])
    sort!(unique!(vcat(s, [j.s for j in path.joins])))
end

function static_solve(dir, name, g, rule, rho; tl, limit, load, R_out, outer=nothing, angles=range(0, pi; length=37)[1:end-1], meshname=name)
    dom = scaled_static(static_domain(; R_out), rho)
    msh, design = generate_mesh(joinpath(dir, "meshes"), meshname * "_m", g, rule, dom; rho, tl)
    o = opening_nt(g; tl); path = P.opening_path(o)
    mesh = tl > 0 ? P.read_gmsh(msh; geometry=:general, halfspace=false, canonical=[("wall", 1), ("liner_inner", 2)], materials=Dict("soil" => 1, "liner" => 2), regions=Dict("interior" => :interior)) :
                    P.read_gmsh(msh; geometry=:general, halfspace=false, canonical=[("wall", 1)], materials=Dict("soil" => 1), regions=Dict("interior" => :interior))
    nu = limit == "drained" ? SOIL_NU : 0.5; stress = LOADS[load]
    rows = [Dict("node" => k, "U" => outer === nothing ? farfield_displacement(mesh.X[1, k], mesh.X[2, k]; G=SOIL_G, nu, stress) : outer(mesh.X[1, k], mesh.X[2, k]; nu, stress)) for k in mesh.sets[:outer]]
    def = Dict{String,Any}("schema" => "porowave-static-verification/1", "mesh" => Dict("gmsh" => basename(msh), "sha256" => bytes2hex(sha256(read(msh)))),
        "material" => Dict("G" => SOIL_G, "nu" => SOIL_NU), "limit" => limit, "outer_displacement" => rows,
        "solver" => Dict("backend" => "mumps", "nq" => 4), "meta" => Dict("shape" => g.type, "rho" => rho, "load" => load))
    if tl > 0
        def["liner"] = Dict("E" => LINER_E, "nu" => 0.2)
        od = opening_dict(g; tl); def["opening"] = Dict(k => od[k] for k in ("center", "shape", "R", "aspect", "tl", "fillet", "profile") if haskey(od, k))
    end
    pfile = joinpath(dir, "meshes", name * "_problem.json"); open(io -> JSON3.write(io, def), pfile, "w")
    prob = P.StaticVerificationProblem(JSON3.read(read(pfile, String), Dict{String,Any}); basedir=joinpath(dir, "meshes"))
    t = time(); sol = P.solve(prob; max_backward_error=1e-9); tsolve = time() - t
    m = sol.mesh; st = campaign_stations(path)
    wall = P.boundary_samples(m, sol.dm, sol.mats, sol.x; set=:wall, mat=1, path, s=st, ps=sol.ps)
    wrec = P.boundary_recovered(m, sol.dm, sol.mats, sol.x; set=:wall, mat=1, path, s=st, ps=sol.ps)   # default (addendum 4)
    out = Dict{String,Any}("name" => name, "rho" => rho, "elements" => size(m.E, 2), "reduced_dofs" => sol.reduced_dofs, "solve_s" => tsolve,
        "backward_error" => sol.diagnostics["backward_error"], "Nw" => design.Nw, "Nl" => design.Nl, "mesh_sha256" => def["mesh"]["sha256"],
        "s" => st, "hoop" => real.(wall.hoop), "wall_normal_stress" => real.(wall.normal_stress), "wall_shear" => real.(wall.shear),
        "p" => real.(wall.p), "hoop_r" => real.(wrec.hoop), "joins" => [j.s for j in path.joins], "perimeter" => path.L, "audit" => audit_mesh(m, o))
    if tl > 0
        m.info[:openings] = [o]
        beam = P.curved_beam_sections(m, sol.dm, sol.mats, sol.x; path, tl, elements=findall(==(2), m.mat), s=st)
        rec = P.curved_beam_recovered(m, sol.dm, sol.mats, sol.x; path, tl, elements=findall(==(2), m.mat), outer_set=:liner_outer, s=st)
        ch = P.chord_convergence(m, sol.dm, sol.mats, sol.x; set=:liner_inner, mat=2, angles, center=path.center)
        merge!(out, Dict("N" => real.(beam.N), "M" => real.(beam.M), "V" => real.(beam.V), "Nr" => real.(rec.N), "Mr" => real.(rec.M), "Vr" => real.(rec.V),
            "straddling_columns" => rec.straddling_columns, "N_side_gap" => [abs(a - b) for (a, b) in beam.N_sides],
            "M_side_gap" => [abs(a - b) for (a, b) in beam.M_sides], "x_mid" => beam.x, "y_mid" => beam.y, "s_mid" => beam.s_mid,
            "chord_theta" => ch.theta, "delta_d" => real.(ch.delta_d), "chord_center" => collect(path.center)))
    else
        ch = P.chord_convergence(m, sol.dm, sol.mats, sol.x; set=:wall, mat=1, angles, center=path.center)
        merge!(out, Dict("chord_theta" => ch.theta, "delta_d" => real.(ch.delta_d)))
    end
    save_result(joinpath("static", name), out)
    println(name, ": elements ", out["elements"], " dofs ", out["reduced_dofs"], " solve ", round(tsolve; digits=1), " s"); flush(stdout)
    sol = nothing; GC.gc(true)
    out
end

hrel(rows) = [maximum(r["rho"] for r in rows) / r["rho"] for r in rows]

"E&H summaries of the design quantities: peaks and values at every curvature jump."
function convergence_summary(rows; qs=("Nr", "Mr", "hoop_r", "N", "M", "hoop"))
    h = hrel(rows); S = Dict{String,Any}()
    for q in qs
        haskey(rows[1], q) || continue
        pk = [maximum(abs, r[q]) for r in rows]; S["peak_" * q] = P.grid_uncertainty(h, pk)
        ref = pk[argmin(h)]; js = rows[1]["joins"]; jr = []
        for (k, sj) in enumerate(js)
            vals = [r[q][argmin(abs.(r["s"] .- sj))] for r in rows]
            u = P.grid_uncertainty(h, vals); push!(jr, merge(u, (; s=sj, U_over_peak=u.U / ref)))
        end
        S["joins_" * q] = jr
        S["max_change_finest_two_over_peak_" * q] = maximum(abs.(rows[end][q] .- rows[end-1][q])) / ref
    end
    S
end

function inglis_campaign(dir)
    g = ellipse_geometry(); rule = base_mesh_rule(; h_jump=1.0)
    outer(x, y; nu, stress) = IndependentInglis.exact_field(x, y; a=2.0, b=1.0, G=SOIL_G, nu, stress).U
    verdict = Dict{String,Any}()
    for limit in ("drained", "ideal_undrained"), load in ("shear", "uniaxial")
        rows = []
        for rho in LEVELS
            r = static_solve(dir, "inglis_$(limit)_$(load)_$(rho)", g, rule, rho; tl=0.0, limit, load, R_out=16.0, outer)
            path = P.opening_path(opening_nt(g; tl=0.0))
            ex = [(w = P.path_eval(path, s); IndependentInglis.wall_hoop(atan(w.x[2] / 1.0, w.x[1] / 2.0); a=2.0, b=1.0, stress=LOADS[load])) for s in r["s"]]
            err = abs.(r["hoop"] .- ex); r["exact_hoop"] = ex
            r["peak_error"] = maximum(err) / maximum(abs, ex)
            # L2 over arc length (uniform stations)
            r["L2_error"] = sqrt(sum(err .^ 2) / sum(abs2, ex))
            er = abs.(r["hoop_r"] .- ex); r["peak_error_r"] = maximum(er) / maximum(abs, ex); r["L2_error_r"] = sqrt(sum(er .^ 2) / sum(abs2, ex))
            push!(rows, r)
        end
        h = hrel(rows); e = [r["peak_error"] for r in rows]
        A = hcat(ones(4), log.(h)); c = A \ log.(e)
        U = P.grid_uncertainty(h, [maximum(abs, r["hoop"]) for r in rows])
        truth = maximum(abs, rows[1]["exact_hoop"])
        verdict["$(limit)_$(load)"] = (; peak_error=e, L2_error=[r["L2_error"] for r in rows], order=c[2], elements=[r["elements"] for r in rows],
            EH_peak=U, actual_error_of_peak=abs(maximum(abs, rows[argmin(h)]["hoop"]) - truth), covered=U.U >= abs(maximum(abs, rows[argmin(h)]["hoop"]) - truth),
            pass=e[argmin(h)] <= 1e-3 && rows[argmin(h)]["L2_error"] <= 5e-4 && c[2] >= 1.5,
            recovered_hoop=(; peak_error=[r["peak_error_r"] for r in rows], L2_error=[r["L2_error_r"] for r in rows],
                order=(A \ log.([r["peak_error_r"] for r in rows]))[2]))
        println(limit, " ", load, ": peak errors ", e, " order ", c[2]); flush(stdout)
    end
    save_result("static/S2a_inglis_verdict", verdict)
end

"Problem data of check (b) for the independent code (shapes, materials, loads); no PoroWave mesh or result."
function write_definitions(dir)
    shapes = Dict{String,Any}()
    for (tag, g) in (("hs", horseshoe_geometry()), ("rr05", rounded_geometry(0.2)))
        path = P.opening_path(opening_nt(g)); shapes[tag] = merge(Dict(string(k) => v for (k, v) in pairs(g)), Dict("centroid" => collect(path.center), "perimeter" => path.L))
    end
    save_result("static/shapes_definitions", Dict("G" => SOIL_G, "nu" => SOIL_NU, "liner_E" => LINER_E, "S0" => S0, "tl" => T_LINING, "R_out" => 20.0, "shapes" => shapes))
end

function independent_campaign(dir)
    write_definitions(dir)
    for (tag, g) in (("hs", horseshoe_geometry()), ("rr05", rounded_geometry(0.2)))
        for limit in ("drained", "ideal_undrained"), load in ("shear", "uniaxial")
            rows = [static_solve(dir, "indep_$(tag)_$(limit)_$(load)_$(rho)", g, base_mesh_rule(), rho; tl=T_LINING, limit, load, R_out=20.0, meshname="indep_$(tag)_$(rho)") for rho in LEVELS]
            save_result("static/S2b_$(tag)_$(limit)_$(load)_convergence", convergence_summary(rows))
        end
    end
end

function diagnosis_campaign(dir)
    g = rounded_geometry(0.2)
    for (fam, rule) in (("graded", base_mesh_rule()), ("ungraded", base_mesh_rule(; h_jump=10.0, theta_e=10.0)))
        for load in ("uniaxial", "shear")
            rows = [static_solve(dir, "diag_$(fam)_$(load)_$(rho)", g, rule, rho; tl=T_LINING, limit="drained", load, R_out=20.0, meshname="diag_$(fam)_$(rho)") for rho in LEVELS]
            save_result("static/S2d_$(fam)_$(load)_convergence", convergence_summary(rows))
        end
    end
end

function sweep_campaign(dir)
    for rf in (0.4, 1.0)
        rows = [static_solve(dir, "sweep_rf$(rf)_$(rho)", rounded_geometry(rf), base_mesh_rule(), rho; tl=T_LINING, limit="drained", load="uniaxial", R_out=20.0) for rho in LEVELS]
        save_result("static/S2s_rf$(rf)_convergence", convergence_summary(rows))
    end
end

let dir = RESULTS
    mkpath(joinpath(dir, "static")); P.load_solver_backend(:mumps)
    for c in split(get(ENV, "SHAPES_STATIC", "inglis"), ",")
        c == "inglis" ? inglis_campaign(dir) : c == "independent" ? independent_campaign(dir) : c == "diagnosis" ? diagnosis_campaign(dir) :
        c == "sweep" ? sweep_campaign(dir) : error("Unknown static campaign $c")
    end
end
