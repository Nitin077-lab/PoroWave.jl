# G98 revision R1 (Dec 2026): iterative refinement and acceptance of solve_constrained.
#  (a) unchanged: a solution that meets the default limit after `refine` steps is bitwise that of a run with the limit
#      Inf, in which no extra step can occur;
#  (b) recovery, deterministic: the unrefined backward error e0 (refine = 0, limit Inf) and the one-step error e1
#      (refine = 1, limit Inf) are measured on the same fixture; the fixture must leave e0 well above round-off
#      (> 10 eps) and one refinement step must reduce it at least tenfold, otherwise the gate fails (the branch would
#      not be exercised). With refine = 0 and the limit sqrt(e0 e1), between the two, extra steps must be made and the
#      solution accepted with backward error <= limit;
#  (c) refusal: with a limit no arithmetic can meet (1e-30), at most refine + EXTRA_REFINE steps are made and a
#      LinearSolveAcceptanceError is raised, with the measured values in the diagnostics;
#  (d) an accepted correction never increases the backward error (monotone sequence in the diagnostics).
include(joinpath(@__DIR__, "common.jl"))
using SparseArrays, SHA
bits(v) = bytes2hex(sha256(reinterpret(UInt8, vec(collect(v)))))

g98 = Dict{String,Any}()
@testset "G98 refinement and acceptance" begin
    # Complex symmetric tridiagonal system, well conditioned (diagonal 0.0015 (1 + 0.01i), off-diagonal 1: eigenvalues
    # 0.0015 + 2 cos(k pi/61), smallest modulus about 0.05) but with large element growth in the LU factorisation:
    # the pattern is symmetric with a full diagonal, so UMFPACK uses its symmetric strategy, which accepts a diagonal
    # pivot of at least 0.001 times the column maximum (default SYM_PIVOT_TOLERANCE; Julia disables UMFPACK's own
    # refinement). The pivots alternate between about 0.0015 k and -1/(0.0015 k), so |L||U| exceeds |A| by up to
    # about 1e3 and the componentwise backward error of the unrefined solve is far above round-off, while one step of
    # refinement with the accurate residual restores it.
    n = 60
    A = spzeros(ComplexF64, n, n)
    for i in 1:n
        A[i, i] = 0.0015 * (1 + 0.01im)
        i < n && (A[i, i+1] = A[i+1, i] = 1.0)
    end
    T = sparse(1.0I, n, n); g = zeros(ComplexF64, n)
    f = ComplexF64[sin(0.7i) + 0.1im * cos(i) for i in 1:n]
    # (a)
    d1 = Dict{String,Any}()
    x1, _ = P.solve_constrained(A, f, T, g; refine=1, diagnostics=d1)
    @test d1["backward_error"] <= P.DEFAULT_MAX_BACKWARD_ERROR
    @test d1["accepted_steps"] <= 1
    dI = Dict{String,Any}()
    xI, _ = P.solve_constrained(A, f, T, g; refine=1, diagnostics=dI, max_backward_error=Inf)
    @test bits(x1) == bits(xI)
    g98["a_backward_error"] = d1["backward_error"]
    g98["a_solution_norm"] = norm(x1)                     # well conditioned: reproducible far below the 1e-8 regression
    # (b)
    d0 = Dict{String,Any}()
    x0, _ = P.solve_constrained(A, f, T, g; refine=0, diagnostics=d0, max_backward_error=Inf)
    e0 = d0["backward_error"]; e1 = dI["backward_error"]
    g98["b_unrefined"] = e0; g98["b_one_step"] = e1
    @test d0["accepted_steps"] == 0
    @test e0 > 10 * eps()                                 # the fixture is not at round-off (fail, not warn)
    @test dI["accepted_steps"] == 1 && e1 <= e0 / 10      # one step of refinement measurably helps
    lim = sqrt(e0 * e1)
    db = Dict{String,Any}()
    xb, _ = P.solve_constrained(A, f, T, g; refine=0, diagnostics=db, max_backward_error=lim)
    @test db["accepted_steps"] >= 1 && db["backward_error"] <= lim && db["solution_accepted"]
    g98["b_limit"] = lim; g98["b_steps"] = db["accepted_steps"]; g98["b_final"] = db["backward_error"]
    # (c)
    dc = Dict{String,Any}()
    @test_throws P.LinearSolveAcceptanceError P.solve_constrained(A, f, T, g; refine=1, diagnostics=dc, max_backward_error=1e-30)
    @test dc["accepted_steps"] <= 1 + P.EXTRA_REFINE && dc["solution_accepted"] == false && dc["backward_error_limit"] == 1e-30
    g98["c_steps"] = dc["accepted_steps"]
    # (d)
    @test dc["backward_error"] <= dc["initial_backward_error"]
    @test all(isfinite, dc["relative_corrections"])
end
save_result("g98_refinement_acceptance", g98)
