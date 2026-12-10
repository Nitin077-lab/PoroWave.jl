# Shapes S3 (dynamic): general-shape lined tunnels through the schema-2 problem file (Gmsh mesh), four levels.
# SHAPES_CASE = one of the keys of DYN_CASES; SHAPES_LEVELS = comma-separated rho values (default: the four levels
# 0.8, 1.0, 1.25, 1.6 of Table 8; the six-mesh uncertainty of hs_sv and hs_ray uses 0.8,1.0,1.25,1.6,2.0,2.5).
include(joinpath(@__DIR__, "shapes_common.jl"))

const BOX = Dict{String,Any}("halfspace" => true, "a" => 8.0, "d" => 12.0, "top" => 12.0, "Lx" => 16.0, "Ly" => 20.0, "Lpml" => 16.0, "hmax" => 0.8)
const F_SV = 0.33
rayleigh_f(soil) = P.omega_for_k(soil, 2pi / (10R_EQ)) / 2pi           # L_w / R_eq = 10

const DYN_CASES = Dict(
    "hs_sv" => (; geometry=horseshoe_geometry, kD=1e-5, wave="SV", wall="sealed", f=:sv),
    "hs_ray" => (; geometry=horseshoe_geometry, kD=1e-5, wave="rayleigh", wall="sealed", f=:rayleigh),
    "rr05_sv" => (; geometry=() -> rounded_geometry(0.2), kD=1e-5, wave="SV", wall="sealed", f=:sv),
    "ci_sv" => (; geometry=circle_geometry, kD=1e-5, wave="SV", wall="sealed", f=:sv),
    "hs_kd3_imp" => (; geometry=horseshoe_geometry, kD=1e-3, wave="SV", wall="sealed", f=3.3),
    "hs_kd3_drn" => (; geometry=horseshoe_geometry, kD=1e-3, wave="SV", wall="drained", f=3.3),
    # alternative horseshoe profiles (equal area), fillet radius and curved side walls
    "hs_sv_rc050" => (; geometry=() -> horseshoe_geometry(rc=0.5), kD=1e-5, wave="SV", wall="sealed", f=:sv),
    "hs_sv_rc0125" => (; geometry=() -> horseshoe_geometry(rc=0.125), kD=1e-5, wave="SV", wall="sealed", f=:sv),
    "hs_sv_ri2_rc050" => (; geometry=() -> horseshoe_geometry(rc=0.5, Ri=2.0), kD=1e-5, wave="SV", wall="sealed", f=:sv),
    "hs_sv_rw3" => (; geometry=() -> horseshoe_geometry(Rw=3.0), kD=1e-5, wave="SV", wall="sealed", f=:sv),
    "hs_sv_slip" => (; geometry=horseshoe_geometry, kD=1e-5, wave="SV", wall="sealed", f=:sv, slip=true),
    # far field and patch square identical at every level (diagnosis of the thrust convergence)
    "ci_sv_fp" => (; geometry=circle_geometry, kD=1e-5, wave="SV", wall="sealed", f=:sv, patch_fixed=true),
    "hs_sv_fp" => (; geometry=horseshoe_geometry, kD=1e-5, wave="SV", wall="sealed", f=:sv, patch_fixed=true))

function problem_dict(c, g, msh, f, npml; tl=T_LINING, slip=false)
    params = merge(BOX, Dict("openings" => [opening_dict(g; tl, slip, Ls=2.9)], "Npml" => npml))
    inc = c.wave == "rayleigh" ? Dict("type" => "rayleigh", "hydraulic" => "sealed", "amplitude" => 1.0) :
        Dict("type" => "vertical_body", "mode" => "SV", "hydraulic" => "sealed", "amplitude" => 1.0)
    Dict{String,Any}("schema" => "porowave-problem/2", "mesh" => Dict("gmsh" => basename(msh), "params" => params),
        "materials" => Dict("ground" => Dict("type" => "Biot", "preset" => "production_material", "kD" => c.kD),
            "concrete" => Dict("type" => "Elastic", "E" => SHAPES_LINER == "concrete" ? 30e9 : 100 * 2e7 * 1.3, "nu" => 0.2, "rho" => 2500.0)),
        "assign" => Dict("soil" => "ground", "liner" => "concrete"),
        "bcs" => [Dict("type" => "dirichlet", "set" => "outer"), Dict("type" => c.wall, "set" => "wall"), Dict("type" => "sealed", "set" => "surface")],
        "loading" => Dict("type" => "drm", "incident" => inc), "analysis" => Dict("type" => "harmonic", "f" => f),
        "pml" => Dict("reach" => 0.0, "attenuation" => 10.0), "solver" => Dict("backend" => "mumps"), "outputs" => [Dict("type" => "summary")])
end

"Generator (opening_mesh) circle of check (c): the declared Nth = 256, 8 lining layers, first wall step 0.004 m (addendum 4)."
const GEN_NTH = 256
const GEN_NL = 8
function generator_problem(c, g, f, npml)
    d = problem_dict(c, g, "unused.msh", f, npml)
    o = Dict("shape" => "circle", "center" => g.center, "R" => g.R, "tl" => T_LINING, "Nth" => GEN_NTH, "Nl" => GEN_NL, "Ls" => 2.9, "dr_wall" => 0.004, "growth" => 1.2, "radial_refinement" => 1)
    d["mesh"] = Dict("generator" => "opening_mesh", "params" => merge(BOX, Dict("openings" => [o], "Npml" => npml)))
    d
end

"Largest wall station spacing on the pieces of largest curvature (the fillets)."
function fillet_spacing(path, st)
    kmax = maximum(P.path_eval(path, s).kappa for s in range(0, path.L; length=4001))
    sp = 0.0
    for (a, b) in zip(st, vcat(st[2:end], st[1] + path.L))
        P.path_eval(path, (a + b) / 2).kappa >= kmax * (1 - 1e-9) && (sp = max(sp, b - a))
    end
    sp
end

function dynamic_level(dir, key, c, rho; rule=base_mesh_rule())
    generator = key == "ci_gen"; c = generator ? DYN_CASES["ci_sv"] : c
    g = c.geometry(); soil = P.production_material(kD=c.kD)
    f = c.f === :sv ? F_SV : c.f === :rayleigh ? rayleigh_f(soil) : c.f
    pml = P.design_body_pml(soil, 2pi * f; x0=BOX["Lx"], y0=-BOX["Ly"], L=BOX["Lpml"], reach=0.0)
    npml = max(20, ceil(Int, sqrt(abs(pml.beta))), ceil(Int, BOX["Lpml"] / BOX["hmax"]))     # addendum 1
    println("PML beta ", pml.beta, " Npml ", npml)
    path = P.opening_path(opening_nt(g)); bb = [extrema(P.path_eval(path, s).x[i] for s in range(0, path.L; length=2001)) for i in 1:2]
    domain = merge(BOX, Dict("type" => "box", "Npml" => npml, "Ls" => 2.9, "patch_h" => 0.25, "patch_fixed" => get(c, :patch_fixed, false), "patch_center" => [(bb[1][1] + bb[1][2]) / 2, (bb[2][1] + bb[2][2]) / 2]))
    mdir = joinpath(dir, "meshes"); name = "$(key)_$(rho)$(LTAG)"; mkpath(mdir)
    if generator
        d = generator_problem(c, g, f, npml); design = (; Nw=GEN_NTH, Nl=GEN_NL, band_layers=0, transition_quality=nothing); msh = nothing
    else
        slip = get(c, :slip, false)
        msh, design = generate_mesh(mdir, name * "_m", g, rule, domain; rho, slip)
        d = problem_dict(c, g, msh, f, npml; slip)
    end
    pfile = joinpath(mdir, name * "_problem.json"); open(io -> JSON3.write(io, d), pfile, "w")
    prob = P.Problem(pfile)
    ne = size(prob.mesh.E, 2); println(name, ": elements ", ne, " Nw ", design.Nw); flush(stdout)
    t = time(); sol = P.solve(prob); tsolve = time() - t
    r = sol.raw; m = r.mesh; o = only(m.info[:openings])
    st = sort!(unique!(vcat(collect(range(0, path.L; length=721)[1:end-1]), [j.s for j in path.joins])))
    beam = P.curved_beam_sections(m, r.dm, r.mats, r.x; path, tl=o.tl, elements=m.info[:liner_elements][1], s=st)
    bb_ = P.curved_beam_barlow(m, r.dm, r.mats, r.x; path, tl=o.tl, elements=m.info[:liner_elements][1], outer_set=:liner_outer_1, s=st)
    # default general-wall observer (protocol addendum 4): Barlow-point sections, 2-point Gauss through each lining element,
    # cubic interpolation in arc length between curvature jumps; wall stresses recovered the same way
    rec = P.curved_beam_recovered(m, r.dm, r.mats, r.x; path, tl=o.tl, elements=m.info[:liner_elements][1], outer_set=:liner_outer_1, s=st)
    wrec = P.boundary_recovered(m, r.dm, r.mats, r.x; set=:wall_1, mat=1, path, s=st, ps=r.ps)
    wall = P.boundary_samples(m, r.dm, r.mats, r.x; set=:wall_1, mat=1, path, s=st, ps=r.ps)
    ch = P.chord_convergence(m, r.dm, r.mats, r.x; set=:liner_inner_1, mat=2, angles=range(0, pi; length=37)[1:end-1], center=path.center)
    ff = P.field(prob.inc, path.center...)
    # pore pressure across the ground boundary layer at the joins and 72 uniform stations: d = delta/16 .. delta/2
    delta = 1 / maximum(imag(P.body_wavenumber(t[2])) for t in P.mode_table(soil, 2pi * f))
    sp = sort!(unique!(vcat(collect(range(0, path.L; length=73)[1:end-1]), [j.s for j in path.joins])))
    offs = [delta / 16, delta / 8, delta / 4, delta / 2]
    soil_el = findall(==(1), m.mat)
    prof = [begin
        pts = [Tuple(P.path_eval(path, si; d=dd).x) for si in sp]
        vals = P.eval_points(m, r.dm, r.mats, r.x, pts; ps=r.ps)
        [v === nothing ? NaN * im : v.p for v in vals]
    end for dd in offs]
    ob = only(r.observations)
    default = Dict{String,Any}("observer" => string(ob.liner_observer))
    if ob.liner_observer === :ring_resultants
        default["theta"] = ob.liner.theta; default["N"] = cplx.(ob.liner.N); default["M"] = cplx.(ob.liner.M)
        # (c1) same mesh, curved-beam observers at the ring-resultant angles (s = R theta on the circle path). The ring
        # observer labels its angles rounded to 1e-6 rad; the stations use the exact nodal angles of the lining-outer
        # nodes (a rounded label lies up to 1e-6 m off a column boundary, where a one-sided value would be taken).
        cx, cy = path.center; nodang = [mod(atan(m.X[2, k] - cy, m.X[1, k] - cx), 2pi) for k in m.sets[:liner_outer_1]]
        rel2(a, b) = abs(mod(a - b + pi, 2pi) - pi)
        th_ex = [(k = argmin([rel2(a, t) for a in nodang]); rel2(nodang[k], t) <= 2e-6 || error("No lining node at angle $t"); nodang[k]) for t in ob.liner.theta]
        sring = o.R .* th_ex; default["theta_exact"] = th_ex
        bring = P.curved_beam_sections(m, r.dm, r.mats, r.x; path, tl=o.tl, elements=m.info[:liner_elements][1], s=sring)
        default["beam_N"] = cplx.(bring.N); default["beam_M"] = cplx.(bring.M)
        bbr = P.curved_beam_barlow(m, r.dm, r.mats, r.x; path, tl=o.tl, elements=m.info[:liner_elements][1], outer_set=:liner_outer_1, s=sring)
        default["barlow_N"] = cplx.(bbr.N); default["barlow_M"] = cplx.(bbr.M)
        rr_ = P.curved_beam_recovered(m, r.dm, r.mats, r.x; path, tl=o.tl, elements=m.info[:liner_elements][1], outer_set=:liner_outer_1, s=sring)
        default["rec_N"] = cplx.(rr_.N); default["rec_M"] = cplx.(rr_.M)
    elseif ob.liner_observer in (:physical_sections, :physical_sections_polar_contract_failed)
        secs = ob.liner.sections
        default["x"] = [q.midpoint[1] for q in secs]; default["y"] = [q.midpoint[2] for q in secs]; default["N"] = [cplx(q.N) for q in secs]; default["M"] = [cplx(q.M) for q in secs]
    end
    out = Dict{String,Any}("case" => key, "rho" => rho, "f" => f, "kD" => c.kD, "wave" => c.wave, "wall_bc" => c.wall, "elements" => ne, "Nw" => design.Nw,
        "Nl" => design.Nl, "band_layers" => design.band_layers, "reduced_dofs" => r.ndof, "timings" => sol.timings, "linear_solve" => r.linear_solve,
        "free_residual" => r.free_residual, "mesh_sha256" => msh === nothing ? bytes2hex(sha256(reinterpret(UInt8, vec(m.X)))) : bytes2hex(sha256(read(msh))), "audit" => audit_mesh(m, o), "transition_quality" => design.transition_quality,
        "s" => st, "joins" => [j.s for j in path.joins], "perimeter" => path.L, "center" => collect(path.center), "area" => path.area,
        "N" => cplx.(beam.N), "M" => cplx.(beam.M), "V" => cplx.(beam.V), "Nb" => cplx.(bb_.N), "Mb" => cplx.(bb_.M), "Vb" => cplx.(bb_.V),
        "Nr" => cplx.(rec.N), "Mr" => cplx.(rec.M), "Vr" => cplx.(rec.V), "hoop_r" => cplx.(wrec.hoop), "barlow_columns" => rec.columns,
        "straddling_columns" => rec.straddling_columns, "x_mid" => beam.x, "y_mid" => beam.y, "s_mid" => beam.s_mid,
        "N_side_gap" => [abs(a - b) for (a, b) in beam.N_sides], "M_side_gap" => [abs(a - b) for (a, b) in beam.M_sides],
        "hoop" => cplx.(wall.hoop), "p" => cplx.(wall.p), "wall_normal_stress" => cplx.(wall.normal_stress), "chord_theta" => ch.theta, "delta_d" => cplx.(ch.delta_d),
        "p_profile" => (; s=sp, offsets=offs, p=[cplx.(q) for q in prof]),
        "free_field_center" => (; U=cplx.(ff.U), p=cplx(ff.p)), "default_observer" => default, "solve_s" => tsolve,
        "band_first" => generator ? nothing : design.band_first, "band_offsets" => generator ? nothing : design.band_offsets,
        "fillet_spacing_max" => generator ? nothing : fillet_spacing(path, Float64.(design.stations)),
        "decay_length" => 1 / maximum(imag(P.body_wavenumber(t[2])) for t in P.mode_table(soil, 2pi * f)))
    save_result(joinpath("dynamic", name), out)
    println(name, ": solve ", round(tsolve; digits=1), " s, |N|max ", maximum(abs, beam.N), " |M|max ", maximum(abs, beam.M), " |Nr|max ", maximum(abs, rec.N),
        " |Mr|max ", maximum(abs, rec.M), " |p|max ", maximum(abs, wall.p)); flush(stdout)
    out
end

let key = ENV["SHAPES_CASE"], dir = RESULTS
    mkpath(joinpath(dir, "dynamic")); P.load_solver_backend(:mumps)
    levels = haskey(ENV, "SHAPES_LEVELS") ? parse.(Float64, split(ENV["SHAPES_LEVELS"], ",")) : key == "ci_gen" ? [1.0] : collect(LEVELS_DYN)
    for rho in levels
        dynamic_level(dir, key, get(DYN_CASES, key, nothing), rho); GC.gc(true)
    end
end
