# G12 Equal-order Q8 mode (A3): PoroWave reproduces the Abaqus UEL discretization exactly.
# (a) element: UWQ8 K, C, M vs UWBASE compiled verbatim from frozen_uw.f (as G1), production and alt material,
#     plus the absorbing-layer damping terms C + a0 M + a1 K (definition for uw_v2.f);
# (b) the n = 0 radial lined benchmark on the IDENTICAL mesh of the Abaqus job UW_Q8_AXIS_lined_N32_h050_v2
#     (prepare_axisymmetric_liner.py: Q8 soil 2..8 m, wall h = 0.05 m, 32 sectors, CPE8R liner 1.9..2.0 m, exact total
#     U, W at r = 8 m, sealed interface), frequency domain, with the induced-field L2 metric of the re-analysis
#     (uel_reanalysis_20261011/reanalysis.py; for a harmonic field its 2-period trapezoid average equals the complex
#     amplitude norm). Abaqus re-analysis: p at 3x3 = 47.27 %, 2x2 = 0.42 %, bilinear L2 projection 0.057 %, U 0.0008 %,
#     W-U 5.70 % (all soil). The FE steady state of the same discretization must reproduce these numbers if the
#     3x3 error is a property of the discretization (sampling of the equal-order pressure), not of Abaqus.
# (c) N64 and nodal-vs-weak wall constraint, mixed Q9/Q1 on the same radii for contrast.
include(joinpath(@__DIR__, "common.jl"))

const PYEXE12 = REFERENCE_PYTHON

function fortran_matrices12(X, props)
    exe = uwbase_driver()
    inp = join(string.(vec(X)), " ") * "\n" * join(string.(props), " ") * "\n"
    vals = parse.(Float64, split(read(pipeline(`$exe`, stdin=IOBuffer(inp)), String)))
    K = permutedims(reshape(vals[1:1024], 32, 32)); C = permutedims(reshape(vals[1025:2048], 32, 32))
    M = permutedims(reshape(vals[2049:3072], 32, 32))
    K, C, M
end

"Radii of prepare_axisymmetric_liner.py (same floating-point operations)."
function abaqus_axis_radii(wall_h)
    radii = [2.0]
    while radii[end] < 3.0 - 1e-10
        push!(radii, min(3.0, radii[end] + wall_h))
    end
    step = wall_h
    while radii[end] < 8.0 - 1e-10
        step = min(0.5, 1.15 * step)
        push!(radii, min(8.0, radii[end] + step))
    end
    radii
end

function axis_material()
    m = JSON3.read(read(joinpath(RESULTS, "axisym_ref.json"), String)).material
    Biot(G=m.G, nu=m.nu, n=m.n, rho_s=m.rho_s, rho_f=m.rho_f, alpha=m.alpha, M=m.Q, kD=m.k_Darcy, g=m.g)
end

"Equal-order (Abaqus) or mixed (PoroWave) radial run on the Abaqus radii."
function axis_run(; segments=32, wall_h=0.05, mode=:q8, constraint=:nodal, ref)
    soilb = axis_material()
    liner = Elastic(E=2.6e10, nu=0.2, rho=2500.0)
    radii = vcat([1.9, 1.95], abaqus_axis_radii(wall_h))
    nl = 2
    mesh = polar_mesh(radii=radii, Nth=segments, mats=vcat(fill(2, nl), fill(1, length(radii) - 1 - nl)))
    mode === :q8 && (mesh = q8mesh(mesh))
    mats = mode === :q8 ? Any[UWQ8(soilb), ElasticQ8R(liner)] : Any[soilb, liner]
    dm = P.build_dofs(mesh, mats)
    c = P.Constraints()
    u8, w8 = ref.outer
    for k in mesh.sets[:outer]
        th = atan(mesh.X[2, k], mesh.X[1, k])
        P.fixnode!(c, dm, k, (U=[u8 * cos(th), u8 * sin(th)], W=[w8 * cos(th), w8 * sin(th)], P=0.0))
    end
    iface = mesh.sets[Symbol("ring_$(nl + 1)")]
    mesh.sets[:wall] = iface
    if constraint === :weak
        P.weak_sealed_wall!(c, mesh, dm; center=(0.0, 0.0))
    else
        for k in iface
            th = atan(mesh.X[2, k], mesh.X[1, k]); P.seal!(c, k, cos(th), sin(th))
        end
    end
    w = 2pi
    A = P.assemble(mesh, dm, mats, w; ps=soilb.G)
    T, gv = P.transformation(dm, c)
    x, nred = P.solve_constrained(A, zeros(ComplexF64, dm.n), T, gv)
    (; mesh, dm, mats, x, nred, soilb)
end

"Sampling points of the soil elements: rule = :g3, :g2, :c (centroid). Returns (r, dA, p, U(2), WmU(2)) per point."
function axis_samples(run, rule)
    mesh, dm, mats, x = run.mesh, run.dm, run.mats, run.x
    pts = rule === :g3 ? P.gauss2d(3) : rule === :g2 ? P.gauss2d(2) : [(0.0, 0.0, 4.0)]
    out = NamedTuple[]
    for e in axes(mesh.E, 2)
        mesh.mat[e] == 1 || continue
        nodes = mesh.E[:, e]; m = mats[1]; Xe = mesh.X[:, nodes]
        ue = P.local_solution(dm, mesh, x, e, m)
        for (xi, eta, wq) in pts
            f = P.point_fields(Xe, m, ue, xi, eta; ps=run.soilb.G)
            N, dN = P.shape(P.autoshp(Xe), xi, eta)
            detJ, _ = P.jacobian(Xe, dN)
            push!(out, (r=hypot(f.x, f.y), x=f.x, y=f.y, dA=detJ * wq, p=f.p, U=f.U, WmU=f.W .- f.U, e=e))
        end
    end
    out
end

"Continuous bilinear (corner-node) L2 projection of the 3x3 pressure, evaluated at the 3x3 points (re-analysis (d))."
function bilinear_projection(run, s3)
    mesh = run.mesh
    corners = unique(vec(mesh.E[1:4, mesh.mat.==1])); id = Dict(k => i for (i, k) in enumerate(corners))
    n = length(corners)
    I_ = Int[]; J_ = Int[]; V_ = Float64[]; b = zeros(ComplexF64, n)
    g3 = P.gauss2d(3); i3 = 0
    vals = ComplexF64[]
    els = unique([s.e for s in s3])
    for (ie, e) in enumerate(els)
        cn = [id[k] for k in mesh.E[1:4, e]]
        for (q, (xi, eta, _)) in enumerate(g3)
            s = s3[(ie-1)*9+q]
            N4 = P.shape_q1(xi, eta)
            for a in 1:4, bb in 1:4
                push!(I_, cn[a]); push!(J_, cn[bb]); push!(V_, s.dA * N4[a] * N4[bb])
            end
            b[cn] .+= s.dA .* N4 .* s.p
        end
    end
    Mp = sparse(I_, J_, V_, n, n)
    pc = Mp \ b
    for (ie, e) in enumerate(els)
        cn = [id[k] for k in mesh.E[1:4, e]]
        for (xi, eta, _) in g3
            push!(vals, sum(P.shape_q1(xi, eta) .* pc[cn]))
        end
    end
    vals
end

"Reference at the sample radii (cached Python evaluation)."
function axis_reference(radii::Vector{Float64}, tag)
    f = joinpath(RESULTS, "axisym_ref_points_$(tag).json")
    keys_ = unique(round.(radii; digits=12))
    if isfile(f)
        d = JSON3.read(read(f, String))
        have = Set(round.(Float64.(d.r); digits=12))
        all(k in have for k in keys_) || rm(f)
    end
    if !isfile(f)
        tf = joinpath(RESULTS, "axisym_radii_$(tag).txt")
        open(tf, "w") do io
            for r in keys_; println(io, @sprintf("%.15g", r)); end
        end
        run(`$PYEXE12 -I $(joinpath(ROOT, "scripts", "axisym_ref_points.py")) $tf $f`)
        rm(tf)
    end
    d = JSON3.read(read(f, String))
    c(v) = complex(v[1], v[2])
    Dict(round(Float64(d.r[i]); digits=12) => (tot=[c(v) for v in d.total[i]], inc=[c(v) for v in d.incident[i]]) for i in eachindex(d.r))
end

"Induced-field L2 errors (complex-amplitude form of the re-analysis metric)."
function l2_induced(samples, vals_num, ref, which::Symbol)
    err = 0.0; den = 0.0; mx = 0.0; pk = 0.0
    for (s, v) in zip(samples, vals_num)
        R = ref[round(s.r; digits=12)]
        if which === :p
            ex = R.tot[3]; inc = R.inc[3]
            d2 = abs2(v - ex); s2 = abs2(ex - inc)
        else
            cth, sth = s.x / s.r, s.y / s.r
            i_ = which === :U ? 1 : 2
            exr = which === :U ? R.tot[1] : R.tot[2] - R.tot[1]
            incr = which === :U ? R.inc[1] : R.inc[2] - R.inc[1]
            ex = [exr * cth, exr * sth]; sc = [(exr - incr) * cth, (exr - incr) * sth]
            d2 = sum(abs2, v .- ex); s2 = sum(abs2, sc)
        end
        err += s.dA * d2; den += s.dA * s2; mx = max(mx, sqrt(d2)); pk = max(pk, sqrt(s2))
    end
    (L2_induced_pct=100 * sqrt(err / den), max_over_induced_peak_pct=100 * mx / pk)
end

g12 = Dict{String,Any}()
@testset "G12 equal-order Q8 (Abaqus discretization)" begin
    prod = production_material()
    alt = Biot(G=1e7, nu=0.3, n=0.35, rho_s=2650.0, rho_f=1000.0, alpha=0.9, M=2e8, kD=1e-5)
    Xq8 = [0.0 1.1 1.3 -0.1 0.55 1.25 0.6 -0.05; 0.0 0.1 1.2 0.9 0.02 0.65 1.1 0.45]
    @testset "element: UWQ8 vs compiled UWBASE" begin
        for (name, m) in (("production", prod), ("alpha0.9_Q2e8", alt))
            props = [m.rho_s, m.rho_f, m.n, m.G, m.nu, m.kD, m.alpha, 1 / m.invM, 1.0, 0.0]
            Kf, Cf, Mf = fortran_matrices12(Xq8, props)
            Kj, Cj, Mj = P.uwq8_KCM(Xq8, UWQ8(m))
            d = Dict("K" => norm(Kf - Kj) / norm(Kf), "C" => norm(Cf - Cj) / norm(Cf), "M" => norm(Mf - Mj) / norm(Mf))
            g12["element_$name"] = d
            @printf("  UWQ8 vs UWBASE (%s): K %.2e  C %.2e  M %.2e\n", name, d["K"], d["C"], d["M"])
            @test all(v < 1e-13 for v in values(d))
            a0, a1 = 0.7, 3e-3
            Kd, Cd, Md = P.uwq8_KCM(Xq8, UWQ8(m; a0=a0, a1=a1))
            dd = norm(Cd - (Cf + a0 * Mf + a1 * Kf)) / norm(Cd)
            g12["damping_terms_$name"] = dd
            @test dd < 1e-13 && Kd == Kj && Md == Mj
        end
    end
    @testset "radial benchmark on the Abaqus N32 h050 mesh" begin
        ax = JSON3.read(read(joinpath(RESULTS, "axisym_ref.json"), String))
        c(v) = complex(v[1], v[2])
        so = ax.soil[Symbol("8.0")]
        refo = (outer=(c(so[1]), c(so[2])),)
        rows = Dict{String,Any}()
        for (tag, segs, wh, mode, cons) in (("N32_h050_q8_nodal", 32, 0.05, :q8, :nodal), ("N32_h050_q8_weak", 32, 0.05, :q8, :weak),
                                             ("N64_h050_q8_nodal", 64, 0.05, :q8, :nodal), ("N32_h050_mixed", 32, 0.05, :mixed, :nodal),
                                             ("N32_h025_q8_nodal", 32, 0.025, :q8, :nodal))
            r = axis_run(segments=segs, wall_h=wh, mode=mode, constraint=cons, ref=refo)
            s3 = axis_samples(r, :g3); s2 = axis_samples(r, :g2); sc = axis_samples(r, :c)
            ref = axis_reference(vcat([s.r for s in s3], [s.r for s in s2], [s.r for s in sc]), "$(segs)_h$(round(Int, 1000wh))_$(mode)")
            res = Dict{String,Any}("dofs" => r.nred)
            res["p_3x3"] = l2_induced(s3, [s.p for s in s3], ref, :p)
            res["p_2x2"] = l2_induced(s2, [s.p for s in s2], ref, :p)
            res["p_centroid"] = l2_induced(sc, [s.p for s in sc], ref, :p)
            res["p_L2proj_bilinear_at_3x3"] = l2_induced(s3, bilinear_projection(r, s3), ref, :p)
            res["U_3x3"] = l2_induced(s3, [s.U for s in s3], ref, :U)
            res["WmU_3x3"] = l2_induced(s3, [s.WmU for s in s3], ref, :WmU)
            wl = [i for (i, s) in enumerate(s3) if s.r - 2.0 < wh]
            res["WmU_3x3_wall_layer"] = l2_induced(s3[wl], [s3[i].WmU for i in wl], ref, :WmU)
            res["p_3x3_wall_layer"] = l2_induced(s3[wl], [s3[i].p for i in wl], ref, :p)
            rows[tag] = res
            @printf("  %-20s dofs %6d | p L2/induced: 3x3 %7.3f %%  2x2 %6.3f %%  centroid %7.3f %%  L2proj %6.3f %% | U %.4f %% | W-U %.3f %% (wall layer %.2f %%)\n",
                tag, r.nred, res["p_3x3"].L2_induced_pct, res["p_2x2"].L2_induced_pct, res["p_centroid"].L2_induced_pct,
                res["p_L2proj_bilinear_at_3x3"].L2_induced_pct, res["U_3x3"].L2_induced_pct, res["WmU_3x3"].L2_induced_pct,
                res["WmU_3x3_wall_layer"].L2_induced_pct)
        end
        g12["radial"] = rows
        abq = Dict("p_3x3" => 47.27, "p_2x2" => 0.4175, "p_centroid" => 52.758, "p_L2proj" => 0.0572, "U" => 0.0008, "WmU" => 5.6963, "WmU_wall_layer" => 15.1789)
        g12["abaqus_reanalysis_N32_h050_kin"] = abq
        q = rows["N32_h050_q8_nodal"]
        d3 = abs(q["p_3x3"].L2_induced_pct - abq["p_3x3"]) / abq["p_3x3"]
        d2 = abs(q["p_2x2"].L2_induced_pct - abq["p_2x2"])
        g12["match_N32_h050"] = Dict("p3x3_rel_diff" => d3, "p2x2_abs_diff_pct_points" => d2)
        @printf("  vs Abaqus re-analysis (N32 h050): p 3x3 %.3f vs %.3f %% (rel. diff %.1e); 2x2 %.3f vs %.3f %%\n",
            q["p_3x3"].L2_induced_pct, abq["p_3x3"], d3, q["p_2x2"].L2_induced_pct, abq["p_2x2"])
        # the 3x3 artefact is a property of the discretization: reproduce it to 2 % (relative), 2x2 to 0.15 points
        @test d3 < 0.02
        @test d2 < 0.15
        @test rows["N32_h050_mixed"]["p_3x3"].L2_induced_pct < 0.5
    end
end
save_result("g12_equal_order", g12)
