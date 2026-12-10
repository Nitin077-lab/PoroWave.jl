# G16 High-frequency Biot regime: omega/omega_c = 0.1, 1, 10, where the slow P wave propagates instead of diffusing
# (G1-G15 all have omega/omega_c << 1 except the manufactured solutions). References: the closed-form column and radial
# drained-cavity solutions (same U-W model, tortuosity included). Production soil with k_D = 1e-1 m/s
# (omega_c = n g/(k_D tau)), tau = 1 (mixed and equal-order UWQ8) and tau = 2 (added mass; mixed only, the UEL has no tau).
# Meshes resolve the slow wavelength (>= 24 elements per lambda_slow). Tolerance 1 % of the field peak (as G11);
# W - U gated for the equal-order element only (mixed: Darcy flux of the Q1 pressure, see G2/G11). The equal-order
# element's pointwise pressure is RECORDED, not gated: once the drag no longer locks W to U (omega/omega_c >~ 0.1) its
# 2x2-point pressure does not converge (1.8 % -> 3.5 % under refinement at omega/omega_c = 0.1, while u_r, W - U and the
# mixed element's p converge), the known pressure weakness of the UEL formulation (sub-record q8_p_refinement).
include(joinpath(@__DIR__, "common.jl"))
include(joinpath(@__DIR__, "closed_form_runs.jl"))

g16 = Dict{String,Any}()
@testset "G16 high-frequency Biot regime" begin
    liner = Elastic(E=26e9, nu=0.2, rho=2500.0)
    for tau in (1.0, 2.0), ratio in (0.1, 1.0, 10.0)
        m = production_material(kD=1e-1, tau=tau)
        wc = m.n * m.g / (m.kD * m.tau); w = ratio * wc
        modes = P.biot_pmodes(m, w)
        kslow = sqrt(modes[2][1]); real(kslow) < 0 && (kslow = -kslow)
        kfast = sqrt(modes[1][1]); real(kfast) < 0 && (kfast = -kfast)
        lam_s = 2pi / real(kslow)
        hmax = min(0.5, lam_s / 24); dy = min(0.01, hmax / 5)
        tag = @sprintf("tau%g_w%g", tau, ratio)
        rec = Dict{String,Any}("omega" => w, "f_Hz" => w / 2pi, "omega_over_omegac" => ratio, "lambda_slow" => lam_s,
                               "lambda_fast" => 2pi / real(kfast), "Im_over_Re_kslow" => imag(kslow) / real(kslow), "hmax" => hmax)
        @printf("  %s: f = %.2f Hz, lambda_slow = %.2f m (Im/Re k_slow %.3f), lambda_fast = %.0f m, hmax = %.3f m\n", tag, w / 2pi, lam_s,
                imag(kslow) / real(kslow), 2pi / real(kfast), hmax)
        for top in (:drained, :sealed), eq in (tau == 1 ? (false, true) : (false,))
            r = column_run(m, w, 20.0; top=top, dy_top=dy, hmax=hmax, eq=eq)
            key = "column_$(top)_$(eq ? "q8" : "mixed")"; pkey = eq ? "2x2" : "nodes"
            rec[key] = Dict("U" => r.U, "WmU" => r.WmU, "p" => r.p, "nel" => r.nel)
            @printf("    %-22s U %.1e  W-U %.1e  p(%s) %.1e  (%d el)\n", key, r.U, r.WmU, pkey, r.p[pkey], r.nel)
            @test r.U < 1e-2
            eq ? (@test r.WmU < 1e-2) : (@test r.p[pkey] < 1e-2)
        end
        for (lname, ln) in (("unlined", nothing), ("liner", liner)), eq in (tau == 1 ? (false, true) : (false,))
            r = radial_drained_run(m, w; Nth=16, dr=dy, hcap=hmax, liner=ln, eq=eq)
            key = "radial_$(lname)_$(eq ? "q8" : "mixed")"
            rec[key] = r
            @printf("    %-22s u_r %.1e  W-U %.1e  p %.1e%s  (%d dofs)\n", key, r["u_r"], r["WmU"], r["p"],
                    haskey(r, "N") ? @sprintf("  N %.1e", r["N"]) : "", r["dofs"])
            @test r["u_r"] < 1e-2
            eq ? (@test r["WmU"] < 1e-2) : (@test r["p"] < 1e-2)
            haskey(r, "N") && @test r["N"] < 1e-2
        end
        g16[tag] = rec
    end
    # finding: equal-order pressure under refinement at omega/omega_c = 0.1 (tau = 1), against the mixed element
    m = production_material(kD=1e-1); w = 0.1 * m.n * m.g / m.kD
    refine = []
    for (hcap, dr) in ((0.5, 0.01), (0.25, 0.005), (0.125, 0.0025))
        rq = radial_drained_run(m, w; Nth=16, dr=dr, hcap=hcap, eq=true); rm = radial_drained_run(m, w; Nth=16, dr=dr, hcap=hcap, eq=false)
        push!(refine, Dict("hcap" => hcap, "dr" => dr, "q8_p" => rq["p"], "q8_u_r" => rq["u_r"], "q8_WmU" => rq["WmU"], "mixed_p" => rm["p"], "mixed_u_r" => rm["u_r"]))
        @printf("  q8 p refinement (w/wc = 0.1) hcap %.3f: q8 p %.1e u_r %.1e W-U %.1e | mixed p %.1e u_r %.1e\n", hcap, rq["p"], rq["u_r"], rq["WmU"], rm["p"], rm["u_r"])
    end
    g16["q8_p_refinement_w0.1"] = refine
    @test refine[end]["mixed_p"] < refine[1]["mixed_p"] / 2     # the mixed pressure converges
end
save_result("g16_highfreq", g16)
