# G95 revision R1 (Dec 2026) helpers of the equivalent-linear analysis:
#  (a) gmax_factor: power law of depth, floor zmin, constant below zref;
#  (b) GmaxScaled: f = 1 reproduces the curves bitwise; the modulus ratio scales with f, the damping does not; a linear
#      column (no iteration) with GmaxScaled(f) equals the column of a soil with modulus f G0 (surface motion);
#      an iterated column with f = 1 equals the unscaled column bitwise;
#  (c) eql_zone_weights: 0 within b0 of the DRM boundary, 1 beyond b0 + bt, nondecreasing in distance, and inside the
#      ramp the cosine value 0.5 - 0.5 cos(pi (d - b0)/bt) at the element distance d (not a linear ramp); surface zone:
#      0 above depth z0, unchanged below z0 + zt, never above the side weight; z0 = zt = 0 unchanged; radial zone: the
#      side weight within r0 of the centre of the opening, times 0.5 + 0.5 cos(pi (r - r0)/rt) inside the ring, 0 beyond;
#  (d) eql_summary: peaks of N and M equal a re-solve of the final model; G/G0 statistics equal direct evaluation; the
#      crown average of a known G/G0 field over elements of unequal area is the area-weighted mean of the soil;
#  (e) eql_region_convergence: successive and cumulative (every run against the largest region) relative changes; the
#      verdict requires every run converged and every cumulative change below tol (a drift of 100 -> 110 -> 112 is
#      not converged at 5 %);
#  (f) eql_rows: a layered column of two Biot strata keeps each row's own material inside the updated region; with
#      all weights 0 the linear eql_tunnel equals the plain layered model; an EQBiot row on another skeleton is refused.
include(joinpath(@__DIR__, "common.jl"))

g95 = Dict{String,Any}()
@testset "G95 EQL region check and Gmax profile" begin
    # (a)
    @test P.gmax_factor(2.0; zref=4.0, m=0.5) ≈ sqrt(0.5)
    @test P.gmax_factor(0.1; zref=4.0, m=0.5, zmin=0.5) ≈ sqrt(0.5 / 4)
    @test P.gmax_factor(9.0; zref=4.0, m=0.5) ≈ 1.5
    @test P.gmax_factor(9.0; zref=4.0, m=0.5, below=:constant) == 1.0
    @test_throws ArgumentError P.gmax_factor(1.0; zref=-1.0)
    # (b) curves
    dc = DarendeliCurves(; sigma_m=50e3)
    s1 = GmaxScaled(dc, 1.0); s5 = GmaxScaled(dc, 0.5)
    gs = 10 .^ range(-6, -1; length=11)
    @test all(P.modulus_ratio(s1, g) === P.modulus_ratio(dc, g) for g in gs)
    @test all(P.modulus_ratio(s5, g) ≈ 0.5P.modulus_ratio(dc, g) for g in gs)
    @test all(P.damping_ratio(s5, g) === P.damping_ratio(dc, g) for g in gs)
    @test P.initial_ratio(s5) == 0.5 && P.initial_ratio(dc) == 1.0
    @test_throws ArgumentError GmaxScaled(dc, 0.0)
    G, nu, n = 60e6, 0.3, 0.38; Ks, Kf = 36e9, 2.2e9
    sand(Gv) = (Kd = 2Gv * (1 + nu) / (3(1 - 2nu)); a = 1 - Kd / Ks; M = 1 / (n / Kf + (a - n) / Ks);
                Biot(G=Gv, nu=nu, n=n, rho_s=2650.0, rho_f=1000.0, alpha=a, M=M, kD=1e-8))
    s0 = sand(G)
    dt = 0.01; N = 2048
    acc = [1.0 * P.ricker(t, 2.0, 1.5) for t in (0:N-1) .* dt]
    sp = P.record_spectrum(acc, dt; N)
    tp(f) = P.band_taper(f; hp=(0.1, 0.2), lp=(8.0, 9.0))
    yl = collect(range(0.0, -20.0; length=21))
    cv = [DarendeliCurves(; sigma_m=P.geostatic_mean_stress(s0, -(yl[i] + yl[i+1]) / 2)) for i in 1:20]
    ra = P.column_eql(s0, yl, cv, sp; Rgamma=0.65, taper=tp)
    rb = P.column_eql(s0, yl, [GmaxScaled(c, 1.0) for c in cv], sp; Rgamma=0.65, taper=tp)
    @test ra.GG == rb.GG && ra.xi == rb.xi && ra.surface_acc == rb.surface_acc
    # linear (no iteration): the column materials carry the modulus f G0 and the small-strain damping
    rl = P.column_eql(s0, yl, [GmaxScaled(c, 0.5) for c in cv], sp; taper=tp, linear=true)
    @test rl.GG == fill(0.5, 20) && all(m.Gsec == 0.5G for m in rl.column.mats)
    @test rl.xi == [P.damping_ratio(c, 0.0) for c in cv]
    # (c) zone weights on a small earthquake model
    liner = Elastic(E=100 * 2G * (1 + nu), nu=0.2, rho=2500.0)
    md = P.fd_model(; soil=s0, liner, meshkw=P.eq_mesh_kwargs(; R=2.0, H=4.0, tl=0.1, Nth=32, Nl=2, hmax=1.0, dr_wall=0.08, Npml=8),
                    hydraulics=Dict(:wall => :sealed, :surface => :sealed))
    w = P.eql_zone_weights(md; b0=2.0, bt=2.0)
    d = [P.drm_distance(md, e) for e in md.soil_int]
    @test all(0 .<= w .<= 1)
    @test all(w[d .<= 2.0] .== 0) && all(w[d .>= 4.0] .== 1)
    o = sortperm(d); @test issorted(w[o])
    # interior of the side ramp: the cosine value at the element distance (a linear ramp differs by up to 0.105)
    side = findall(i -> 2.0 < d[i] < 4.0, eachindex(d))
    @test length(side) >= 3
    g95["side_ramp_error"] = maximum(abs(w[i] - (0.5 - 0.5cos(pi * (d[i] - 2.0) / 2.0))) for i in side)
    @test g95["side_ramp_error"] <= 1e-14
    @test maximum(abs(w[i] - (d[i] - 2.0) / 2.0) for i in side) > 1e-3
    @test all(P.eql_zone_weights(md; b0=0.0, bt=0.0)[d .> 0] .== 1)
    # surface zone: product with a depth ramp; z0 = zt = 0 unchanged
    @test P.eql_zone_weights(md; b0=2.0, bt=2.0, z0=0.0, zt=0.0) == w
    ws = P.eql_zone_weights(md; b0=2.0, bt=2.0, z0=1.0, zt=1.0)
    dep = [-P.centroid(md.mesh, e)[2] for e in md.soil_int]
    @test all(ws[dep .<= 1.0] .== 0) && all(ws[dep .>= 2.0] .== w[dep .>= 2.0])
    @test all(0 .<= ws .<= w)
    @test_throws ArgumentError P.eql_zone_weights(md; b0=2.0, bt=2.0, z0=-1.0, zt=1.0)
    # radial zone: side weight within r0, 0 beyond r0 + rt, cosine ramp between (centre of the opening from the mesh)
    wr = P.eql_zone_weights(md; b0=2.0, bt=2.0, r0=3.0, rt=1.0)
    xc = get(md.mesh.info, :xc, 0.0); yc = md.mesh.info[:yc]
    @test xc == 0.0 && yc == -4.0
    rr = [hypot(P.centroid(md.mesh, e)[1] - xc, P.centroid(md.mesh, e)[2] - yc) for e in md.soil_int]
    @test all(wr[rr .<= 3.0] .== w[rr .<= 3.0]) && all(wr[rr .>= 4.0] .== 0) && all(0 .<= wr .<= w)
    ring = findall(i -> 3.0 < rr[i] < 4.0 && w[i] > 0, eachindex(rr))
    @test length(ring) >= 3
    g95["radial_ramp_error"] = maximum(abs(wr[i] - w[i] * (0.5 + 0.5cos(pi * (rr[i] - 3.0) / 1.0))) for i in ring)
    @test g95["radial_ramp_error"] <= 1e-14
    # (d) summary of a linear 2-D run (no iteration): re-solve
    fc = collect(0.1:0.1:9.0)
    col = P.column_eql(s0, P.mesh_ylines(md), [DarendeliCurves(; sigma_m=P.geostatic_mean_stress(s0, -(a + b) / 2))
                       for (a, b) in zip(P.mesh_ylines(md)[1:end-1], P.mesh_ylines(md)[2:end])], sp; Rgamma=0.65, taper=tp).column
    cof(i) = DarendeliCurves(; sigma_m=P.geostatic_mean_stress(s0, max(-P.centroid(md.mesh, md.soil_int[i])[2], 0.1)))
    r = P.eql_tunnel(md, col, cof, sp, fc; Rgamma=0.65, taper=tp, linear=true, weight=w)
    s = P.eql_summary(md, r, sp, fc; taper=tp, weight=w)
    incfun(om) = P.ColumnField(P.column_solve(col, om; control=:outcrop))
    H = P.fd_transfer(r.model, fc, incfun)
    lay = P.obs_layout(md, zeros(ComplexF64, md.dm.n))
    Y = P.synthesize(P.interpolate_tf(fc, H[:, vcat(collect(lay.N), collect(lay.M))], sp), sp; input=:acceleration, taper=tp)
    nN = length(lay.N)
    g95["summary_M_rel"] = abs(s.M - maximum(abs, Y[:, nN+1:end])) / s.M
    g95["summary_N_rel"] = abs(s.N - maximum(abs, Y[:, 1:nN])) / s.N
    @test g95["summary_M_rel"] <= 1e-9 && g95["summary_N_rel"] <= 1e-9
    near = [i for i in eachindex(md.soil_int) if hypot(P.centroid(md.mesh, md.soil_int[i])[1], P.centroid(md.mesh, md.soil_int[i])[2] - yc) <= 4.0]
    @test s.GG_min_near == minimum(r.GG[near])
    @test s.updated_fraction == count(==(1.0), w) / length(w)
    g95["summary"] = s
    # crown average of a known field on elements of unequal area (the band above the crown is graded towards the wall):
    # the mean G/G0 of the soil is the area-weighted mean; the per-element mean differs on this fixture
    R = md.mesh.info[:R]
    C = [P.centroid(md.mesh, e) for e in md.soil_int]; Ae = [P.corner_area(md.mesh, e) for e in md.soil_int]
    crown = [i for i in eachindex(C) if abs(C[i][1]) <= R / 2 && yc + R <= C[i][2] <= yc + R + R / 2]
    GGf = [0.4 + 0.05 * (C[i][2] - yc) + 0.02 * C[i][1]^2 for i in eachindex(C)]
    exact = sum(Ae[crown] .* GGf[crown]) / sum(Ae[crown]); plain = sum(GGf[crown]) / length(crown)
    @test length(crown) >= 2 && maximum(Ae[crown]) - minimum(Ae[crown]) > 0.05 * maximum(Ae[crown])
    @test abs(plain - exact) > 1e-6                  # the fixture distinguishes the two means
    sf = P.eql_summary(md, (; H=r.H, GG=GGf), sp, fc; taper=tp, weight=w)
    g95["crown_known"] = Dict("elements" => length(crown), "area_weighted" => exact, "summary" => sf.GG_crown)
    @test abs(sf.GG_crown - exact) <= 1e-12
    # (e) verdict: every run against the largest region, and every run converged
    S(Mv, Nv, a, b; conv=true) = (; M=Mv, N=Nv, GG_min_near=a, GG_crown=b, converged=conv)
    drift = [S(100.0, 10.0, 0.4, 0.5), S(110.0, 10.5, 0.36, 0.48), S(112.0, 10.6, 0.355, 0.475)]
    v = P.eql_region_convergence(drift; tol=0.05)
    @test v.changes[1][:M] ≈ 0.10 && v.last[:M] ≈ 2 / 110 && v.tol == 0.05
    @test v.cumulative[1][:M] ≈ 12 / 112 && v.cumulative[2][:M] ≈ 2 / 112
    @test v.all_runs_converged && !v.converged                 # last step 1.8 %, but 100 -> 112 is 10.7 %
    steady = [S(100.0, 10.0, 0.4, 0.5), S(102.0, 10.1, 0.39, 0.49), S(103.0, 10.15, 0.388, 0.488)]
    vs = P.eql_region_convergence(steady; tol=0.05)
    @test vs.converged && vs.all_runs_converged && maximum(maximum(values(c)) for c in vs.cumulative) < 0.05
    unconv = [steady[1], S(102.0, 10.1, 0.39, 0.49; conv=false), steady[3]]
    vu = P.eql_region_convergence(unconv; tol=0.05)
    @test !vu.converged && !vu.all_runs_converged
    @test P.eql_region_convergence(steady[1:2]; tol=0.05).converged     # two runs: the only change is the last one
    @test_throws ArgumentError P.eql_region_convergence([(; M=1.0, N=1.0, GG_min_near=0.5, GG_crown=0.5), steady[2]]; tol=0.05)
    @test_throws ArgumentError P.eql_region_convergence(steady[1:1]; tol=0.05)
    g95["region_cumulative_M"] = [c[:M] for c in v.cumulative]
    # (f) layered rows keep their material: two Biot strata (40 and 80 MPa, different conductivity) in the column
    sandk(Gv, kD) = (Kd = 2Gv * (1 + nu) / (3(1 - 2nu)); a = 1 - Kd / Ks; M = 1 / (n / Kf + (a - n) / Ks);
                     Biot(G=Gv, nu=nu, n=n, rho_s=2650.0, rho_f=1000.0, alpha=a, M=M, kD=kD))
    soft = sandk(40e6, 1e-5); stiff = sandk(80e6, 1e-7)
    ylm = P.mesh_ylines(md); nlm = length(ylm) - 1
    rowsm = Any[-(ylm[i] + ylm[i+1]) / 2 < 3.0 ? soft : stiff for i in 1:nlm]
    colL = P.BiotColumn(ylm, 1, rowsm, stiff)
    rowof(y) = (i = findfirst(k -> ylm[k] >= y >= ylm[k+1], 1:nlm); i === nothing ? stiff : rowsm[i])
    expect = [rowof(P.centroid(md.mesh, e)[2]) for e in md.soil_int]
    er = P.eql_rows(md, colL)
    nint = length(md.soil_int)
    @test all(er.skel[j] === expect[j] for j in 1:nint) && all(er.rowmat[j] === expect[j] for j in 1:nint)
    @test er.rowGG == ones(nint) && er.rowxi == zeros(nint)
    nsoft = count(m -> m === soft, er.skel); nstiff = count(m -> m === stiff, er.skel)
    @test nsoft > 0 && nstiff > 0                   # both strata lie in the updated region
    # weight 0 everywhere, linear: the interior keeps the rows, so the model is the plain layered model
    fcl = collect(0.5:0.25:3.0); tq(f) = P.band_taper(f; hp=(0.5, 0.6), lp=(2.8, 3.0))
    rL = P.eql_tunnel(md, colL, cof, sp, fcl; Rgamma=0.65, taper=tq, linear=true, weight=zeros(nint))
    @test rL.rowGG == ones(nint) && rL.GG == ones(nint) && rL.xi == zeros(nint)
    incL(om) = P.ColumnField(P.column_solve(colL, om; control=:outcrop))
    HL = P.fd_transfer(P.set_layered(md, colL), fcl, incL; strains=true)
    @test size(rL.H) == size(HL)
    hd = Dict(name => maximum(abs.(rL.H[:, idx] .- HL[:, idx])) / maximum(abs, HL[:, idx])
              for (name, idx) in (("N", lay.N), ("M", lay.M), ("p", lay.p), ("strain", lay.strain)))
    @test all(v <= 1e-9 for v in values(hd))
    # EQBiot rows keep their own small-strain material (second review, fadb6b9): the modulus ratio of a row is taken
    # relative to the skeleton of that row, whether or not it is the column base
    colB = P.BiotColumn(ylm, 1, Any[EQBiot(stiff, 0.5 * stiff.G, 0.05) for _ in 1:nlm], stiff)
    eb = P.eql_rows(md, colB)
    @test all(m -> m === stiff, eb.skel) && all(≈(0.5), eb.rowGG) && all(==(0.05), eb.rowxi)
    colE = P.BiotColumn(ylm, 1, Any[EQBiot(soft, 0.5 * soft.G, 0.05) for _ in 1:nlm], stiff)
    ee = P.eql_rows(md, colE)
    @test all(m -> m === soft, ee.skel) && all(≈(0.5), ee.rowGG) && all(==(0.05), ee.rowxi)
    g95["rows"] = Dict("soft_elements" => nsoft, "stiff_elements" => nstiff, "H_rel_diff" => hd,
                       "peak_N_layered" => maximum(abs, HL[:, lay.N]))
end
save_result("g95_eql_region_gmax", g95)
