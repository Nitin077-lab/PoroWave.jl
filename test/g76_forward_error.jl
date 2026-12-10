# G76 Forward-error estimate of the linear solve and the automatic fallback (`solve_constrained(...; certify)`,
# `run_tunnel(...; max_forward_error)`).
# (a) 1-norm estimator against exact norms of small dense matrices;
# (b) estimate against the true error: a small saturated block (184 unknowns) is solved exactly in 256-bit arithmetic
#     for conductivities from 1e-2 to 1e-12 m/s, with the absolute and the relative factorisation. For every group
#     (U, W, p, W - U) the estimate must not be below the true error by more than the stated factor;
# (c) the estimate does not change the solution; the fallback of `run_tunnel` switches to the relative factorisation
#     when the limit is exceeded (the fixture must make the relative estimate at least ten times smaller, so that a
#     limit between the two exists and the automatic branch is always exercised) and raises an error when no strategy
#     meets it.
# The record keeps, for every solve, the accepted componentwise backward error (an algebraic acceptance measure) and the
# actual error of the relative flow W - U against the 256-bit solution separately: a small backward error does not
# bound the flux error of an ill-conditioned block.
include(joinpath(@__DIR__, "common.jl"))
using SHA, Random
bits(v) = bytes2hex(sha256(reinterpret(UInt8, vec(collect(v)))))

g76 = Dict{String,Any}()
@testset "G76 forward error of the linear solve" begin
    @testset "1-norm estimator" begin
        rng = MersenneTwister(20261113); worst = 1.0
        for n in (1, 2, 7, 40), trial in 1:5
            B = randn(rng, ComplexF64, n + 3, n) .* exp.(4 .* randn(rng, n + 3, n))
            est = P.norm1_estimate(x -> B * x, v -> B' * v, n)
            exact = maximum(sum(abs, B; dims=1))
            @test est <= exact * (1 + 1e-12)
            worst = min(worst, est / exact)
        end
        @test worst > 1 / 3                       # the estimator is a lower bound, within a factor of 3 here
        g76["estimator_worst_ratio"] = worst
    end

    function block(kD)
        m = production_material(kD=kD); w = 2pi * 1.0
        mesh = P.rect_mesh(0.0, 1.0, -1.0, 0.0, 3, 3); mats = Any[m]
        dm = P.build_dofs(mesh, mats); c = P.Constraints()
        for k in 1:size(mesh.X, 2)
            mesh.X[2, k] < -1 + 1e-12 && P.fixnode!(c, dm, k)
        end
        T, g = P.transformation(dm, c)
        A = P.assemble(mesh, dm, mats, w; ps=m.G)
        f = zeros(ComplexF64, dm.n)
        for k in 1:size(mesh.X, 2)                 # surface traction with a horizontal variation (drives flow)
            mesh.X[2, k] > -1e-12 && (f[dm.U[2, k]] = 1e3 * (1 + mesh.X[1, k]); f[dm.U[1, k]] = 3e2im)
        end
        (; m, mesh, dm, T, g, A, f)
    end
    function exact(b)
        setprecision(BigFloat, 256) do
            Tt = sparse(transpose(b.T)); Ar = Matrix(Tt * b.A * b.T); rhs = Tt * (b.f .- b.A * b.g)
            y = Complex{BigFloat}.(Ar) \ Complex{BigFloat}.(rhs)
            ComplexF64.(b.T * ComplexF64.(y)), b.T * y           # rounded and 256-bit raw solutions
        end
    end
    function true_errors(b, x, xb)
        dm = b.dm; U = vec(dm.U); W = vec(dm.W[dm.W .> 0]); Pd = dm.P[dm.P .> 0]
        rel(a, e) = Float64(maximum(abs.(a .- e)) / maximum(abs.(e)))
        flux(v) = [v[dm.W[i, k]] - v[dm.U[i, k]] for k in axes(dm.U, 2) for i in 1:2 if dm.W[i, k] > 0 && !iszero(b.T[dm.W[i, k], :]) ]
        Dict("U" => rel(x[U], xb[U]), "W" => rel(x[W], xb[W]), "p" => rel(x[Pd], xb[Pd]), "W-U" => rel(flux(x), flux(xb)),
             # W - U formed from absolute W and U stored in Float64: the error of the exact solution rounded to Float64.
             # A reference error, not a lower bound: another Float64 solution may have a smaller W - U error.
             "W-U reference" => rel(flux(ComplexF64.(xb)), flux(xb)) + eps())
    end

    @testset "estimate against the true error" begin
        rows = Any[]; solves = Any[]; lowest = Inf; highest = 0.0
        for kD in (1e-2, 1e-5, 1e-8, 1e-10, 1e-12), mode in (:absolute, :relative)
            b = block(kD); _, xb = exact(b)
            d = Dict{String,Any}()
            x, _ = P.solve_constrained(b.A, b.f, b.T, b.g; diagnostics=d, certify=(; classes=P.dof_classes(b.dm), pairs=P.relative_pairs(b.dm)),
                                       relative_pairs=mode === :relative ? P.relative_pairs(b.dm) : nothing)
            te = true_errors(b, x, xb); fe = d["forward_error"]
            for gname in ("U", "W", "p", "W-U")
                ratio = fe[gname] / max(te[gname], 1e-300)
                lowest = min(lowest, ratio); te[gname] > 1e-15 && (highest = max(highest, ratio))
                push!(rows, Dict("kD" => kD, "mode" => string(mode), "group" => gname, "true" => te[gname], "estimate" => fe[gname],
                                 "backward_error" => d["backward_error"], "reference_error" => gname == "W-U" ? te["W-U reference"] : eps()))
            end
            # accepted backward error and actual flux error, reported separately
            push!(solves, Dict("kD" => kD, "mode" => string(mode), "accepted_backward_error" => d["backward_error"],
                               "accepted_steps" => d["accepted_steps"], "flux_true_error" => te["W-U"],
                               "flux_reference_error" => te["W-U reference"], "flux_estimate" => fe["W-U"]))
            @printf("  kD %.0e %-8s berr %.1e | true/estimate  U %.1e/%.1e  W %.1e/%.1e  p %.1e/%.1e  W-U %.1e/%.1e\n", kD, mode, d["backward_error"],
                    te["U"], fe["U"], te["W"], fe["W"], te["p"], fe["p"], te["W-U"], fe["W-U"])
        end
        @printf("  estimate / true error: lowest %.2g, highest %.2g\n", lowest, highest)
        @test lowest >= 1                               # never below the true error in these cases
        g76["rows"] = rows; g76["solves"] = solves; g76["lowest_ratio"] = lowest; g76["highest_ratio"] = highest
        g76["block_relative_pairs"] = length(P.relative_pairs(block(1e-2).dm))
        # Output accuracy of the returned (absolute) solution: both strategies return absolute W and U, so W - U formed
        # afterwards is limited by their Float64 representation; the reference is the error of the exact 256-bit solution
        # rounded to Float64 (2.7e-9 at kD 1e-12). This is a reference error, not a lower bound (a Float64 solution can
        # fall below it). Both strategies must come within a factor 10 of it, and the relative
        # factorisation must have the tighter estimate. This checks the returned output and the estimator, not a better
        # true flow from the relative factorisation, which the absolute output cannot show. (The analyses at low conductivity assemble the relative unknowns directly, where W - U is the unknown
        # itself: G72, G77.) Until Dec 2026 this check required a smaller true error for the relative factorisation,
        # which the absolute output cannot show (both errors were equal, 2.65e-9).
        e(kD, mode, gname, key="true") = only(r[key] for r in rows if r["kD"] == kD && r["mode"] == string(mode) && r["group"] == gname)
        for kD in (1e-2, 1e-5, 1e-8, 1e-10, 1e-12), mode in (:absolute, :relative)
            @test e(kD, mode, "W-U") <= 10 * e(kD, mode, "W-U", "reference_error") + 1e-15
        end
        @test e(1e-12, :relative, "W-U", "estimate") < 1e-3 * e(1e-12, :absolute, "W-U", "estimate")
    end

    @testset "solution unchanged; fallback and refusal" begin
        b = block(1e-10)
        x0, _ = P.solve_constrained(b.A, b.f, b.T, b.g)
        x1, _ = P.solve_constrained(b.A, b.f, b.T, b.g; diagnostics=Dict{String,Any}(), certify=(; classes=P.dof_classes(b.dm), pairs=P.relative_pairs(b.dm)))
        @test bits(x0) == bits(x1)
        soil = production_material(kD=1e-10); liner = Elastic(E=2.6e9, nu=0.2, rho=2500.0); w = 2pi * 0.7
        meshkw = (R=2.0, h=6.0, tl=0.2, Nl=2, Nth=12, Ls=3.0, dr_wall=0.15, gr=1.25, gout=1.25, hmax=4.0, a=8.0, d=12.0, Lx=16.0, Ly=20.0, Lpml=12.0, Npml=8)
        common = (; soil, liner, omega=w, inc=P.vertical_body(soil, w; kind=:SV, hydraulic=:sealed, amplitude=1e-4),
                  pml=P.design_body_pml(soil, w; x0=16.0, y0=-20.0, L=12.0, attenuation=10.0, reach=0.0, order=2), meshkw, ps=soil.G, verbose=false)
        r0 = P.run_tunnel(; common...)
        rI = P.run_tunnel(; common..., max_forward_error=Inf)
        @test bits(r0.x) == bits(rI.x) && !haskey(r0.linear_solve, :forward_error) && rI.linear_solve.solve_strategy == "absolute"
        fa = rI.linear_solve.forward_error
        @printf("  tunnel, kD 1e-10, absolute: U %.1e  W %.1e  p %.1e  W-U %.1e\n", fa["U"], fa["W"], fa["p"], fa["W-U"])
        rr = P.run_tunnel(; common..., reduced_unknowns=:relative, max_forward_error=Inf)
        fr = rr.linear_solve.forward_error
        @printf("  tunnel, kD 1e-10, relative: U %.1e  W %.1e  p %.1e  W-U %.1e\n", fr["U"], fr["W"], fr["p"], fr["W-U"])
        g76["tunnel"] = Dict("absolute" => fa, "relative" => fr,
                             "absolute_accepted_backward_error" => rI.linear_solve.backward_error,
                             "relative_accepted_backward_error" => rr.linear_solve.backward_error,
                             "absolute_flux_estimate" => fa["W-U"], "relative_flux_estimate" => fr["W-U"])
        g76["tunnel_reduced_unknowns"] = rI.ndof
        # the automatic fallback must be exercised: the fixture has to separate the two strategies by a factor 10
        @test rr.linear_solve.forward_error_max < rI.linear_solve.forward_error_max / 10
        tol = sqrt(rI.linear_solve.forward_error_max * rr.linear_solve.forward_error_max)      # between the two strategies
        ra = P.run_tunnel(; common..., max_forward_error=tol)
        @test startswith(ra.linear_solve.solve_strategy, "relative (automatic") && ra.linear_solve.forward_error_max <= tol
        @test bits(ra.x) == bits(rr.x)
        @test ra.linear_solve.forward_error_absolute == fa
        g76["fallback"] = Dict("limit" => tol, "strategy" => ra.linear_solve.solve_strategy,
                               "accepted_forward_error_max" => ra.linear_solve.forward_error_max,
                               "accepted_backward_error" => ra.linear_solve.backward_error)
        @test_throws P.LinearSolveAcceptanceError P.run_tunnel(; common..., max_forward_error=1e-300)
        @test_throws ArgumentError P.run_tunnel(; common..., max_forward_error=-1.0)
    end
end
save_result("g76_forward_error", g76)
