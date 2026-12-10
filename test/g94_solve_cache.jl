# G94 reuse of the constraint reduction and of the MUMPS symbolic analysis across frequencies (FD_REUSE, solve_cache.jl),
# revision R1 (Dec 2026). Shallow lined tunnel in saturated sand (as G93), vertical SV, five frequencies, then the same
# frequencies on a layered copy of the model (set_layered: same T, other materials). Checks:
#  (a) the cached reduction equals T' A T to round-off;
#  (b) every observation group of the reused path (liner N, liner M, wall p, ground displacement, soil strains) equals
#      the default path within 1e-9 of the peak of that group at that frequency (each group scaled by itself, so a
#      group of small magnitude, e.g. the strains, is not hidden behind the forces);
#  (c) the map is built once and the analysis reused for every later solve (also across the layered copy);
#  (d) a model with another constraint matrix gets a new cache (the previous instance released).
include(joinpath(@__DIR__, "common.jl"))

g94 = Dict{String,Any}()
@testset "G94 solve cache" begin
    P.load_solver_backend(:mumps); P.FD_BACKEND[] = :mumps
    G, nu, n = 60e6, 0.3, 0.38; Ks, Kf = 36e9, 2.2e9
    Kd = 2G * (1 + nu) / (3(1 - 2nu)); a = 1 - Kd / Ks; M = 1 / (n / Kf + (a - n) / Ks)
    soil = Biot(G=G, nu=nu, n=n, rho_s=2650.0, rho_f=1000.0, alpha=a, M=M, kD=1e-5)
    liner = Elastic(E=100 * 2G * (1 + nu), nu=0.2, rho=2500.0)
    kw = P.eq_mesh_kwargs(; R=2.0, H=4.0, tl=0.1, Nth=32, Nl=2, hmax=1.0, dr_wall=0.08, Npml=8)
    hyd = Dict(:wall => :sealed, :surface => :sealed)
    md = P.fd_model(; soil, liner, meshkw=kw, hydraulics=hyd, surface_x=[-6.0, 0.0, 6.0], points=[(0.0, -9.0)])
    freqs = [0.5, 1.0, 2.0, 4.0, 6.0]
    obs(m, f) = (w = 2pi * f; inc = vertical_body(soil, w; kind=:SV, hydraulic=:sealed);
                 P.fd_observe(m, P.fd_solve(m, w, inc), inc; strains=true))
    # (a) reduction map
    c = P.SolveCache(md.T)
    A = P.assemble(md.meq, md.dm, md.emats, 2pi; pml=P.fd_pml(md, 2pi), ps=md.ps)
    Ar0 = sparse(transpose(md.T)) * A * md.T; Ar1 = P.reduce_cached!(c, A)
    g94["reduction_rel_diff"] = norm(Ar1 - Ar0, Inf) / norm(Ar0, Inf)
    @test g94["reduction_rel_diff"] <= 1e-14
    # (b), (c)
    md2 = P.set_layered(md, P.BiotColumn(P.mesh_ylines(md), 1, Any[EQBiot(soil, 0.6G, 0.05) for _ in 1:length(P.mesh_ylines(md))-1], soil))
    P.FD_REUSE[] = false
    t = time(); ref = [obs(m, f) for m in (md, md2) for f in freqs]; g94["default_s"] = time() - t
    P.FD_REUSE[] = true; P.FD_CACHE[] = nothing
    t = time(); new = [obs(m, f) for m in (md, md2) for f in freqs]; g94["reuse_s"] = time() - t
    cc = P.FD_CACHE[]
    lay = P.obs_layout(md, zeros(ComplexF64, md.dm.n))
    groups = [("N", collect(lay.N)), ("M", collect(lay.M)), ("p", collect(lay.p)),
              ("displacement", vcat(collect(lay.surf), collect(lay.pts))), ("strain", collect(lay.strain))]
    @test all(!isempty(idx) for (_, idx) in groups) && all(length(y) == last(lay.strain) for y in ref)
    byg = Dict{String,Float64}()
    for (name, idx) in groups
        scales = [maximum(abs, y[idx]) for y in ref]
        @test all(>(0), scales)
        byg[name] = maximum(maximum(abs.(x[idx] .- y[idx])) / sc for (x, y, sc) in zip(new, ref, scales))
    end
    g94["max_rel_diff_by_group"] = byg
    g94["max_rel_diff"] = maximum(values(byg))
    # reference scale of each group (default path, unlayered model, 1 Hz): deterministic solve outputs for the record
    g94["reference_peaks_1Hz"] = Dict(name => maximum(abs, ref[2][idx]) for (name, idx) in groups)
    g94["builds"] = cc.builds; g94["hits"] = cc.hits; g94["factor_reuses"] = cc.factor_reuses
    @printf("G94: max rel diff %.2e, builds %d, hits %d, factor reuses %d, default %.1f s, reuse %.1f s\n", g94["max_rel_diff"],
            cc.builds, cc.hits, cc.factor_reuses, g94["default_s"], g94["reuse_s"]); flush(stdout)
    @test all(v <= 1e-9 for v in values(byg))
    @test cc.builds == 1 && cc.hits == 2length(freqs) - 1 && cc.factor_reuses == 2length(freqs) - 1
    # (d) another model
    md3 = P.fd_model(; soil, liner, meshkw=P.eq_mesh_kwargs(; R=2.0, H=4.0, tl=0.1, Nth=24, Nl=2, hmax=1.0, dr_wall=0.08, Npml=8), hydraulics=hyd)
    obs(md3, 1.0)
    @test P.FD_CACHE[] !== cc && P.FD_CACHE[].builds == 1 && cc.handle === nothing
    P.FD_REUSE[] = false; P.release_cache!(P.FD_CACHE[]); P.FD_CACHE[] = nothing; P.FD_BACKEND[] = :umfpack
end
save_result("g94_solve_cache", g94)
