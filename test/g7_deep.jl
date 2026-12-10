# G7 Deep limit: h/R = 40, lambda/R = 500 vs the Kirsch closed form (solution document Sec. 10,
# TUSTRevised.deep_wall) with the incident stresses at the centre, for both families, drained (pressure-free
# Biot) and ideal undrained (aB = 1, 1/M = 0, kD = 1e-12, sealed).
# Kirsch contains only the n = 0, 2 harmonics; the incident stress gradient across the opening adds odd harmonics
# of relative size ~kR (1.3 %), and the even harmonics differ only by O((kR)^2, (R/h)^2). The gate compares the
# even-harmonic part f_e(theta) = [f(theta) + f(theta+pi)]/2 (exact projection on even n); raw differences are reported.
include(joinpath(@__DIR__, "tust_compare.jl"))

even(f) = (n = length(f); [(f[i] + f[mod1(i + n ÷ 2, n)]) / 2 for i in 1:n])

g7 = Dict{String,Any}()
@testset "G7 deep limit vs Kirsch" begin
    R = 2.0; LR = 500.0; kt = 2pi / (LR * R); hR = 40.0
    S = TUST_SOIL
    for mode in (:drained, :undrained)
        soil = mode === :drained ?
            Biot(G=S.G, nu=S.nu, n=S.n, rho_s=tust_rho_s(), rho_f=S.rho_f, alpha=1.0, M=0.0, kD=1e-8) :
            Biot(G=S.G, nu=S.nu, n=S.n, rho_s=tust_rho_s(), rho_f=S.rho_f, alpha=1.0, invM=0.0, kD=1e-12)
        w = omega_for_k(soil, kt; hydraulic=:sealed)
        inc = rayleigh(soil, w; ux0=P.tust_ux0(mode, 0.3)[1], hydraulic=:sealed)
        k = real(inc.k)
        for (mname, mk) in (("base", limit_mesh(hR=hR)), ("fine", limit_mesh(hR=hR, Nth=96, dr_wall=R / 400)))
            pml = design_pml(x0=mk.Lx, y0=-mk.Ly, L=mk.Lpml, k=k, xref=mk.Lx)
            res = P.run_tunnel(soil=soil, omega=w, inc=inc, meshkw=mk, pml=pml, verbose=false)
            wf = res.wall; th = wf.theta; AkG = k * S.G
            kir = tust_deep(mode, 0.3, hR, k * R, th)
            fh = P.normal_shear(wf.stt ./ AkG, mode); fd = P.normal_shear(P.diametral(wf.ur), mode)  # Delta d in units of A (A = 1 m)
            rec = Dict{String,Any}("dofs" => res.ndof)
            for br in (:normal, :shear)
                hoopK = [v.hoop for v in kir[br]]; ddK = [2v.ur_tot for v in kir[br]]
                hf = getfield(fh, br); df = getfield(fd, br)
                rec["hoop_$br"] = Dict("err_even_over_peak" => maximum(abs.(even(hf) .- hoopK)) / maximum(abs.(hoopK)),
                    "err_raw_over_peak" => maximum(abs.(hf .- hoopK)) / maximum(abs.(hoopK)), "peak" => maximum(abs.(hoopK)))
                rec["dd_$br"] = Dict("err_even_over_peak" => maximum(abs.(even(df) .- ddK)) / maximum(abs.(ddK)),
                    "err_raw_over_peak" => maximum(abs.(df .- ddK)) / maximum(abs.(ddK)), "peak" => maximum(abs.(ddK)))
                if mode === :undrained
                    # wall pore pressure: p = u^I - [s_tt - (s0xx + s0yy)]/2 (Sec. 10)
                    f0 = tust_incident(:undrained, 0.3, hR, k * R, 0.0, -hR, tust_branch_phase(:undrained, 0.3, hR, k * R, br))
                    pK = [f0.p - (hk - (f0.sxx + f0.syy)) / 2 for hk in hoopK]
                    pf = getfield(P.normal_shear(wf.p ./ AkG, mode), br)
                    rec["p_$br"] = Dict("err_even_over_peak" => maximum(abs.(even(pf) .- pK)) / maximum(abs.(pK)),
                        "err_raw_over_peak" => maximum(abs.(pf .- pK)) / maximum(abs.(pK)), "peak" => maximum(abs.(pK)))
                end
            end
            g7["$(mode)_$(mname)"] = rec
            for kk in sort([q for q in keys(rec) if rec[q] isa Dict])
                @printf("  %-9s %-4s %-12s even-harmonic err/peak %.2e   raw err/peak %.2e  (Kirsch peak %.4f)\n", mode, mname, kk,
                    rec[kk]["err_even_over_peak"], rec[kk]["err_raw_over_peak"], rec[kk]["peak"])
                @test rec[kk]["err_even_over_peak"] < 0.01
            end
        end
    end
end
save_result("g7_deep", g7)
