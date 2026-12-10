# G2 Manufactured solutions: smooth complex-operator problem on the unit square with curved
# (non-affine) interior elements, Dirichlet U,W on three sides and exact solid/fluid tractions on
# the top side. Rates for (a) production-like ratios, (b) ideal undrained 1/M = 0, aB = 1,
# (c) drained limit (M = 0 pressure-free path, and M/G = 1e-6). Locking sweep over M/G.
include(joinpath(@__DIR__, "common.jl"))

include(joinpath(@__DIR__, "mms_defs.jl"))

g2 = Dict{String,Any}()
@testset "G2 manufactured solutions" begin
    cases = [("a_production_ratios", mms_material(alpha=0.9993981481481482, invM=1 / 564.5579127937023)),
             ("b_ideal_undrained", mms_material(alpha=1.0, invM=0.0)),
             ("c1_drained_M0_pressure_free", mms_material(alpha=1.0, invM=Inf)),
             ("c2_drained_M1e-6", mms_material(alpha=1.0, invM=1e6)),
             ("d_tortuosity_1.8", mms_material(alpha=0.9993981481481482, invM=1 / 564.5579127937023, tau=1.8))]
    for (name, m) in cases
        ns = [2, 4, 8, 16, 32]
        # for M/G = 1e-6 the pressure p = -M(...) is tiny; manufacture p of that physical size
        psc = name == "c2_drained_M1e-6" ? 1e-6 : 1.0
        errs = [mms_solve(m, n; pscale=psc)[1] for n in ns]
        eU = [e.U for e in errs]; eW = [e.W for e in errs]; ep = [e.p for e in errs]; eH = [e.H1U for e in errs]
        egp = [e.H1p for e in errs]; eWr = [e.Wrec for e in errs]
        rU, rW, rp, rH = rates(eU), rates(eW), rates(ep), rates(eH)
        rgp = P.pressure_free(m) ? Float64[] : rates(egp); rWr = P.pressure_free(m) ? Float64[] : rates(eWr)
        @printf("  %-28s U L2 %s rates %s\n", name, join([@sprintf("%.2e", v) for v in eU], " "), join([@sprintf("%.2f", v) for v in rU], " "))
        @printf("  %-28s W L2 rates %s | H1(U) rates %s | p L2 %s rates %s\n", "", join([@sprintf("%.2f", v) for v in rW], " "),
            join([@sprintf("%.2f", v) for v in rH], " "), join([@sprintf("%.2e", v) for v in ep], " "), join([@sprintf("%.2f", v) for v in rp], " "))
        P.pressure_free(m) || @printf("  %-28s grad p L2 rates %s | recovered W L2 %s rates %s\n", "", join([@sprintf("%.2f", v) for v in rgp], " "),
            join([@sprintf("%.2e", v) for v in eWr], " "), join([@sprintf("%.2f", v) for v in rWr], " "))
        g2[name] = Dict("n" => ns, "U_L2" => eU, "W_L2" => eW, "p_L2" => ep, "U_H1" => eH, "gradp_L2" => egp, "rate_U" => rU,
            "rate_W" => rW, "rate_p" => rp, "rate_H1" => rH, "rate_gradp" => rgp, "Wrec_L2" => eWr, "rate_Wrec" => rWr)
        # asymptotic rates: Q2 L2 ~ 3, H1 ~ 2, Q1 pressure L2 ~ 2. W (no deviatoric fluid stiffness) is fixed by the
        # discrete generalized Darcy law, i.e. by grad p_h (Q1: O(h)) smoothed by the L2 projection on Q2: rate >= 1,
        # observed 1.7-1.8; with p = 0 (pressure-free) W is algebraic in U and converges at the Q2 rate 3.
        @test rU[end] > 2.8 && rH[end] > 1.85
        @test rW[end] > (P.pressure_free(m) ? 2.8 : 1.4)
        if !P.pressure_free(m)
            @test rp[end] > 1.85
            @test rWr[end] > 1.85          # recovered W: superconvergent grad p (O(h^2)) instead of the Q1 gradient (O(h))
        end
    end
    # locking sweep: fixed 8x8 mesh, aB = 1, M/G from 1e-6 to infinity, exact p fixed
    MG = [1e-6, 1e-2, 1.0, 1e2, 1e4, 1e6, 1e8, Inf]
    sweep = map(MG) do r
        m = mms_material(alpha=1.0, invM=isinf(r) ? 0.0 : 1 / r)
        mms_solve(m, 8)[1]
    end
    eU = [s.U for s in sweep]; ep = [s.p for s in sweep]
    spreadU = maximum(eU) / minimum(eU); spreadp = maximum(ep[3:end]) / minimum(ep[3:end])
    @printf("  locking sweep (8x8, aB=1): M/G = %s\n     U L2 = %s\n     p L2 = %s\n", join(string.(MG), " "),
        join([@sprintf("%.3e", v) for v in eU], " "), join([@sprintf("%.3e", v) for v in ep], " "))
    g2["locking_sweep"] = Dict("M_over_G" => [isinf(r) ? "Inf" : r for r in MG], "U_L2" => eU, "p_L2" => ep,
        "U_spread" => spreadU, "p_spread_MG_ge_1" => spreadp)
    @test spreadU < 1.5     # no locking: U error independent of M/G within 50 %
    @test spreadp < 1.5
end
save_result("g2_mms", g2)
