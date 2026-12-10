# G71 unit checks of the earthquake / equivalent-linear building blocks (fast, no 2-D sweep):
# FFT vs direct DFT, Hermitian inverse, synthesis sign convention, spline exactness, Darendeli anchors, EQBiot and
# DampedBiot reductions to the existing element, column homogeneous limits, ColumnField interpolation, DRM operators.
include(joinpath(@__DIR__, "common.jl"))
rec71 = Dict{String,Any}("status" => "PASS")

@testset "G71 earthquake / EQL units" begin
    # FFT vs DFT
    x = ComplexF64[sin(0.3k) + im * cos(1.7k^1.3) for k in 0:63]
    D = [sum(x[n+1] * cispi(-2k * n / 64) for n in 0:63) for k in 0:63]
    y = P.fft2!(copy(x), -1)
    @test maximum(abs.(y .- D)) / maximum(abs, D) < 1e-13
    @test maximum(abs.(P.fft2!(copy(y), 1) ./ 64 .- x)) < 1e-13
    # real round trip
    r = [exp(-((k - 40) / 7)^2) * cos(0.4k) for k in 0:99]
    sp = P.record_spectrum(r, 0.01; N=256)
    @test maximum(abs.(P.inverse_real(sp.X, 256)[1:100] .- r)) < 1e-13
    # synthesis convention: harmonic input at a bin, H = exp(i phi) (PoroWave e^{-iwt}) -> Re[H z e^{-iwt}]
    N = 512; dt = 0.01; k0 = 17; w = 2pi * k0 / (N * dt); t = (0:N-1) .* dt
    u = cos.(w .* t)                       # = Re[1 e^{-i w t}]
    sp = P.record_spectrum(u, dt; N=N)
    H = zeros(ComplexF64, N ÷ 2 + 1, 1); H[k0+1, 1] = cis(0.7)
    yv = P.synthesize(H, sp)[:, 1]
    @test maximum(abs.(yv .- real.(cis(0.7) .* cis.(-w .* t)))) < 1e-12
    # acceleration input / acceleration output = displacement ratio
    ya = P.synthesize(H, P.record_spectrum(-w^2 .* u, dt; N=N); input=:acceleration, derivative=2)[:, 1]
    @test maximum(abs.(ya .- (-w^2) .* real.(cis(0.7) .* cis.(-w .* t)))) < 1e-9 * w^2
    # spline reproduces a cubic exactly in the interior (natural ends -> check a linear function)
    xc = collect(0.0:0.5:5.0); lin = ComplexF64.(2 .* xc .+ 1 .+ im .* xc)
    xe = collect(0.1:0.37:4.9)
    @test maximum(abs.(P.cubic_spline(xc, lin, xe) .- (2 .* xe .+ 1 .+ im .* xe))) < 1e-12
    # Darendeli anchors: G/Gmax(gamma_r) = 1/2; damping D(0) = Dmin; Masing series continuity
    c = DarendeliCurves(; PI=0.0, OCR=1.0, sigma_m=101325.0)
    @test isapprox(c.gamma_r, 0.000352; rtol=1e-12) && isapprox(P.modulus_ratio(c, c.gamma_r), 0.5; rtol=1e-12)
    @test isapprox(c.Dmin, 0.008005; rtol=1e-12) && P.damping_ratio(c, 0.0) == c.Dmin
    rec71["darendeli"] = Dict("GG_at_1e-3" => P.modulus_ratio(c, 1e-3), "xi_at_1e-3" => P.damping_ratio(c, 1e-3), "xi_at_1e-5" => P.damping_ratio(c, 1e-5))
    g1 = 0.999e-3 * c.gamma_r; g2 = 1.001e-3 * c.gamma_r
    @test abs(P.damping_ratio(c, g1) - P.damping_ratio(c, g2)) < 1e-6
    @test P.damping_ratio(c, 1e-2) > P.damping_ratio(c, 1e-4) > c.Dmin
    # EQBiot with xi = 0 and Gsec = G reproduces the Biot element matrix; DampedBiot(a0 = 0) the Biot K, C, M
    soil = production_material(kD=1e-5)
    X = [0.0 1 1 0 0.5 1 0.5 0 0.5; -1 -1 0 0 -1 -0.5 0 -0.5 -0.5] .* 1.3
    S0 = P.element_matrix(X, soil, 3.0; ps=soil.G)
    S1 = P.element_matrix(X, EQBiot(soil, soil.G, 0.0), 3.0; ps=soil.G)
    @test maximum(abs.(S0 .- S1)) <= 1e-14 * maximum(abs, S0)
    K0, C0, M0 = P.element_KCM(X, soil; ps=soil.G); K1, C1, M1 = P.element_KCM(X, DampedBiot(soil, 0.0); ps=soil.G)
    @test K0 == K1 && C0 == C1 && M0 == M1
    eq = EQBiot(soil, 0.5soil.G, 0.05)
    @test isapprox(abs(eq.G), 0.5soil.G; rtol=1e-14) && imag(eq.G) < 0
    # Column: homogeneous column = half-space; outcrop motion = surface motion; field = 2A cos(k y)
    colerr = Float64[]
    for kD in (1e-5, 1e-3)
        s = production_material(kD=kD)
        yl = collect(range(0, -20; length=41))
        col = BiotColumn(yl, 1, Any[s for _ in 1:40], s)
        for f in (0.5, 2.0, 5.0)
            om = 2pi * f; sol = column_solve(col, om; control=:outcrop)
            k = P.body_wavenumber(P.biot_smode(s, om)[1])
            # exact homogeneous half-space, incident A e^{ik(y+D)} at the base y = -D, outcrop 2A = 1:
            # U(y) = 2A e^{ikD} cos(k y) = e^{ikD} cos(k y) (surface = outcrop motion delayed by D/V_S)
            exh = [cis(0) * exp(im * k * 20) * cos(k * y) for y in sol.levels]
            err = maximum(abs.(sol.Ux .- exh)) / maximum(abs, exh)
            @test err < 2e-4
            push!(colerr, err)
            inc = vertical_body(s, om; kind=:SV, hydraulic=:sealed)
            # vertical_body has unit incident at y = 0: total = e^{iky} + e^{-iky} = 2 cos ky; W/U ratio check
            fb = P.field(inc, 0.0, -7.0)
            cf = ColumnField(sol)
            fc = P.field(cf, 3.0, -7.0)
            @test abs(fc.W[1] / fc.U[1] - fb.W[1] / fb.U[1]) < 1e-4 * abs(fb.W[1] / fb.U[1])
        end
    end
    # DRM operators vs drm_force (small free-field box, homogeneous soil)
    s = production_material(kD=1e-4)
    kw = P.eq_mesh_kwargs(R=0.0, a=4.0, d=4.0, Lx=6.0, Ly=7.0, Lpml=3.0, Npml=4, hmax=1.0)
    md = P.fd_model(; soil=s, meshkw=kw, hydraulics=Dict(:surface => :sealed))
    BK, BC, BM = P.drm_operators(md.meq, md.dm, md.emats; ps=md.ps)
    om = 2pi * 1.3; inc = vertical_body(s, om; kind=:SV, hydraulic=:sealed)
    u0 = zeros(ComplexF64, md.dm.n)
    ln = unique(vec(md.mesh.E[:, md.mesh.region .== :layer]))
    P.nodal_incident!(u0, md.mesh, md.dm, ln, inc; ps=md.ps)
    f1 = (BK .- (im * om) .* BC .- om^2 .* BM) * u0
    f0, _ = P.drm_force(md.meq, md.dm, md.emats, om, inc; ps=md.ps)
    @test norm(f1 .- f0) / norm(f0) < 1e-12
    rec71["column_homogeneous_error"] = colerr
    # drm_distance: sides x = +-a and base y = -d (not the surface)
    e1 = argmin([abs(P.centroid(md.mesh, e)[1] + 3.5) + abs(P.centroid(md.mesh, e)[2] + 0.5) for e in md.soil_int])
    @test isapprox(P.drm_distance(md, md.soil_int[e1]), 4.0 - abs(P.centroid(md.mesh, md.soil_int[e1])[1]); atol=1e-12)
    # wavelength rule of the rows (addendum 6): every row of a designed segment satisfies h <= min(hmax, lambda / n)
    ylc = [0.0, -2.0, -5.0, -9.0]; Gc = [40e6, 10e6, 5e6]; rho = 2000.0
    rows = P.wavelength_rows(ylc, Gc, rho, 8.0; nlambda=20, hmax=1.0, fixed=[0.0, -5.0, -9.0], keep=[(0.0, -5.0)])
    @test rows[1:3] == [0.0, -2.0, -5.0] && rows[end] == -9.0
    lam = sqrt(5e6 / rho) / 8
    @test all(rows[i] - rows[i+1] <= lam / 20 + 1e-12 for i in 3:length(rows)-1) && length(rows) - 3 == ceil(Int, 4 / (lam / 20))
    res = P.column_resolution(rows, vcat(40e6, 10e6, fill(5e6, length(rows) - 3)), rho, 8.0)
    @test minimum(res[3:end]) >= 20
    rec71["wavelength_rows"] = Dict("rows" => length(rows) - 1, "min_el_per_lambda" => minimum(res[3:end]))
    # extra mesh rows: empty keyword leaves the mesh unchanged; given rows appear as element lines
    kwb = (; openings=[(; R=1.0, center=(0.0, -2.5), tl=0.1, Nth=16, Nl=2, Ls=1.3, dr_wall=0.05)], halfspace=true, a=3.0, d=5.0,
           top=3.0, Lx=4.0, Ly=6.0, Lpml=2.0, Npml=4, hmax=1.0)
    m0 = P.opening_mesh(; kwb...); m1 = P.opening_mesh(; kwb..., ylines_extra=Float64[])
    @test m0.X == m1.X && m0.E == m1.E && m0.region == m1.region
    m2 = P.opening_mesh(; kwb..., ylines_extra=[-0.3, -4.4, -5.5])
    @test all(y -> y in m2.info[:ylines], (-0.3, -4.4, -5.5))
    @test_throws ArgumentError P.opening_mesh(; kwb..., ylines_extra=[-2.0])      # inside the opening patch
    rec71["mesh_rows"] = Dict("base_elements" => size(m0.E, 2), "extra_rows_elements" => size(m2.E, 2))
    # under-relaxed property update (addendum 10): relax = 1 is the plain update (the same array), 0.5 the midpoint,
    # values outside (0, 1] are rejected by the update and by eql_tunnel before any solve
    o = [0.9, 0.5, 0.2]; nw = [0.3, 0.6, 0.2]
    @test P.relaxed_update(o, nw, 1.0) === nw && P.relaxed_update(o, nw, 1) === nw
    @test maximum(abs.(P.relaxed_update(o, nw, 0.5) .- [0.6, 0.55, 0.2])) < 1e-15
    @test maximum(abs.(P.relaxed_update(o, nw, 0.25) .- (0.75 .* o .+ 0.25 .* nw))) < 1e-15
    for bad in (0.0, -0.5, 1.5)
        @test_throws ArgumentError P.relaxed_update(o, nw, bad)
    end
    @test_throws DimensionMismatch P.relaxed_update(o, nw[1:2], 0.5)
    sr = production_material(kD=1e-4)
    colr = BiotColumn(collect(range(0, -8; length=9)), 1, Any[sr for _ in 1:8], sr)
    spr = P.record_spectrum(zeros(64), 0.01; N=64)
    @test_throws ArgumentError P.eql_tunnel(md, colr, i -> c, spr, [0.5, 1.0]; relax=0.0)
    @test_throws ArgumentError P.eql_tunnel(md, colr, i -> c, spr, [0.5, 1.0]; relax=1.2)
    rec71["relaxed_update"] = Dict("midpoint" => P.relaxed_update(o, nw, 0.5))
    # plan Phase 2 (11 Nov 2026): patch averaging of the strain, Anderson acceleration, option checks
    S, ar = P.patch_average_operator(md)
    @test size(S, 1) == length(md.soil_int) && all(ar .> 0)
    @test maximum(abs.(sum(S; dims=2) .- 1)) < 1e-14                       # weights of each patch sum to one
    @test maximum(abs.(S * fill(3.7, size(S, 2)) .- 3.7)) < 1e-14          # a uniform strain is unchanged
    @test all(S[i, i] > 0 for i in 1:size(S, 1))
    Alin = [0.95 0.02 0.0; 0.02 0.9 0.03; 0.0 0.03 0.5]; bl = [0.1, 0.2, 0.3]  # contraction (radius ~0.96), slow plain iteration
    @test maximum(abs.(eigvals(Alin))) < 0.97
    xs = (I - Alin) \ bl; gfun(x) = Alin * x .+ bl
    st = P.AndersonState(3); x = zeros(3); itA = 0
    while norm(x .- xs) > 1e-12 && itA < 50
        x = P.anderson_step!(st, x, gfun(x), 1.0); itA += 1
    end
    xp = zeros(3); itP = 0
    while norm(xp .- xs) > 1e-12 && itP < 5000
        xp = gfun(xp); itP += 1
    end
    @test norm(x .- xs) < 1e-12 && itA < itP ÷ 5                          # Anderson converges, much faster than plain
    @test_throws ArgumentError P.eql_tunnel(md, colr, i -> c, spr, [0.5, 1.0]; average=:node)
    @test_throws ArgumentError P.eql_tunnel(md, colr, i -> c, spr, [0.5, 1.0]; measure=:mean)
    @test_throws ArgumentError P.eql_tunnel(md, colr, i -> c, spr, [0.5, 1.0]; anderson=-1)
    @test_throws ArgumentError P.eql_tunnel(md, colr, i -> c, spr, [0.5, 1.0]; variable=:modulus)   # Phase 2b option check
    @test P.GAMMA_FLOOR > 0 && log(P.GAMMA_FLOOR) < log(1e-6)
    rec71["phase2"] = Dict("anderson_iterations" => itA, "plain_iterations" => itP)
    save_result("g71_eql_units", rec71)
end
