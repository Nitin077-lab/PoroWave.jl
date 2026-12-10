# G72 Relative reduced unknowns (w = W - U in the factorisation; plan of 10 November 2026, Phase 1).
# Shallow unlined tunnel under a Rayleigh wave at k_D = 1e-12, 1e-6 (ideal undrained soil) and production soil:
# (a) reduced_unknowns = :relative reproduces the :absolute wall fields; (b) its backward error after the single
# default refinement step is at round-off for every soil; (c) unit checks of the transform (constrained dofs stay
# absolute; default path untouched). Optional (POROWAVE_G72_MUMPS=1 with MUMPS loaded): the symmetric MUMPS
# factorisation, which fails in absolute unknowns at k_D = 1e-12, succeeds in relative unknowns.
include(joinpath(@__DIR__, "common.jl"))
include(joinpath(@__DIR__, "tust_compare.jl"))
g72 = Dict{String,Any}("status" => "PASS")
const G72_MUMPS = get(ENV, "POROWAVE_G72_MUMPS", "") == "1"
G72_MUMPS && (using MUMPS)

@testset "G72 relative reduced unknowns" begin
    # transform: pairs with a constrained member stay absolute
    T = sparse([1, 2, 3, 4, 5], [1, 2, 3, 4, 4], [1.0, 1.0, 1.0, 1.0, 0.5], 5, 4)      # dofs 4 and 5 share reduced unknown 4
    Q = P.relative_transform(T, [(2, 1), (3, 4), (5, 1)])
    @test Q == sparse([1, 2, 3, 4, 2], [1, 2, 3, 4, 1], ones(5), 4, 4)                   # only (2,1); pairs with a tied dof stay absolute
    @test P.relative_transform(sparse(1.0I, 3, 3), Tuple{Int,Int}[]) == sparse(1.0I, 3, 3)
    und(kD) = Biot(G=TUST_SOIL.G, nu=TUST_SOIL.nu, n=TUST_SOIL.n, rho_s=tust_rho_s(), rho_f=TUST_SOIL.rho_f, alpha=1.0, invM=0.0, kD=kD)
    for (name, soil, mode) in (("undrained_kD1e-12", und(1e-12), :undrained), ("undrained_kD1e-6", und(1e-6), :undrained),
                               ("production", production_material(), :production))
        R = 2.0; LR = mode === :production ? 100.0 : 500.0
        w = omega_for_k(soil, 2pi / (LR * R); hydraulic=:sealed)
        ux0 = mode === :undrained ? P.tust_ux0(:undrained, 0.3)[1] : 1e-3 + 0im
        inc = rayleigh(soil, w; ux0=ux0, hydraulic=:sealed)
        mk = limit_mesh(hR=2.0)
        pml = design_pml(x0=mk.Lx, y0=-mk.Ly, L=mk.Lpml, k=real(inc.k), xref=mk.Lx)
        run(mode_; backend=:umfpack, lim=mode_ === :relative ? 1e-12 : 1e-9) = (d = Dict{String,Any}(); t0 = time();
            r = P.run_tunnel(soil=soil, omega=w, inc=inc, meshkw=mk, pml=pml, verbose=false, reduced_unknowns=mode_, diagnostics=d, backend=backend,
                             max_backward_error=lim); (r, d, time() - t0))
        ra, da, ta = run(:absolute); rr, dr, tr = run(:relative)
        ch(f) = maximum(abs.(f(rr.wall) .- f(ra.wall))) / maximum(abs.(f(ra.wall)))
        rec = Dict{String,Any}("backward_error_absolute" => da["backward_error"], "backward_error_relative" => dr["backward_error"],
                               "initial_backward_error_absolute" => da["initial_backward_error"], "initial_backward_error_relative" => dr["initial_backward_error"],
                               "pairs" => dr["relative_unknown_pairs"], "change_stt" => ch(x -> x.stt), "change_p" => ch(x -> x.p), "change_ur" => ch(x -> x.ur),
                               "seconds_absolute" => ta, "seconds_relative" => tr)
        @printf("  %-18s backward error abs %.1e rel %.1e | wall change stt %.1e p %.1e ur %.1e | %.1f s vs %.1f s\n", name,
                da["backward_error"], dr["backward_error"], rec["change_stt"], rec["change_p"], rec["change_ur"], ta, tr)
        @test dr["backward_error"] <= 1e-15 && dr["relative_unknown_pairs"] > 0 && da["relative_unknown_pairs"] == 0
        @test rec["change_stt"] < 1e-7 && rec["change_ur"] < 1e-7 && (maximum(abs.(ra.wall.p)) == 0 || rec["change_p"] < 1e-7)
        if G72_MUMPS
            ok_abs = try run(:absolute; backend=:mumps); true catch; false end
            rm_, dm_, tm = run(:relative; backend=:mumps)
            rec["mumps_absolute_succeeds"] = ok_abs; rec["mumps_relative_backward_error"] = dm_["backward_error"]; rec["mumps_relative_seconds"] = tm
            @printf("    MUMPS symmetric: absolute %s; relative backward error %.1e (%.1f s)\n", ok_abs ? "succeeds" : "FAILS", dm_["backward_error"], tm)
            @test dm_["backward_error"] <= 1e-15
            @test maximum(abs.(rm_.wall.stt .- ra.wall.stt)) / maximum(abs.(ra.wall.stt)) < 1e-7
        end
        g72[name] = rec
    end
    save_result("g72_relative_unknowns", g72)
end
