# G11 Draining boundaries (A2) against closed-form harmonic Biot solutions (src/analytic_biot.jl).
# (a) 1-D column, drained top (the draining-surface option, p = 0) and sealed top for contrast: base y = -L moves
#     with U = W = 1 (rigid impermeable), lateral rollers (x-components fixed). Two regimes:
#     A: production soil, 1 Hz, k_D = 1e-5 (slow-wave/drainage layer delta_s = sqrt(2 c_h/w) = 0.11 m), L = 20 m;
#     B: alpha = 0.9, M = 2e8, k_D = 1e-4, 10 Hz (dynamic column, ~0.65 fast wavelengths).
#     Mesh graded towards the top and the base (first element dy_top at both ends), mixed Q9/Q1 (p = 0 strongly) and the equal-order UWQ8
#     (Abaqus element; drained = natural fluid boundary, no constraint).
# (b) Radial cavity R = 2 m in an annulus to Ro = 8 m (production soil, 1 Hz), exact U_r, W_r at Ro:
#     unlined drained wall (p = 0, traction free) and a draining liner (E = 26 GPa, t = 0.1 m, bonded, p = 0 at r = R),
#     i.e. hyd_wall = :drained of run_tunnel on the curved polar mesh.
# Mixed element: the pointwise relative displacement W - U at a drained boundary is the Darcy flux of the Q1 pressure,
# accurate to O(dr/delta_s) only (documented W limitation, G2); it is recorded but gated for the equal-order element.
# Tolerance: 1 % of the peak of each field (p, U, W - U; liner thrust), the plan target; p is the quantity that the
# drainage boundary layer controls.
include(joinpath(@__DIR__, "common.jl"))

include(joinpath(@__DIR__, "closed_form_runs.jl"))

g11 = Dict{String,Any}()
@testset "G11 draining boundaries" begin
    prod = production_material()
    altm = Biot(G=1e7, nu=0.3, n=0.35, rho_s=2650.0, rho_f=1000.0, alpha=0.9, M=2e8, kD=1e-4)
    @testset "1-D column, drained / sealed top" begin
        for (tag, m, f, L) in (("A_production_1Hz", prod, 1.0, 20.0), ("B_dynamic_10Hz", altm, 10.0, 20.0))
            w = 2pi * f
            rg = regime(m, w, 1.0, 1.0)
            ds = sqrt(2rg.c_h / w)
            g11["column_$(tag)_regime"] = Dict("c_h" => rg.c_h, "delta_slow" => ds, "omega_over_omegac" => rg.omega_over_omegac)
            for top in (:drained, :sealed), eq in (false, true), dyt in (ds / 2, ds / 10)
                r = column_run(m, w, L; top=top, dy_top=dyt, eq=eq)
                key = "column_$(tag)_$(top)_$(eq ? "Q8equal" : "mixed")_dytop$(round(dyt / ds; digits=2))delta"
                g11[key] = Dict("U" => r.U, "WmU" => r.WmU, "p" => r.p, "elements" => r.nel, "p_peak" => r.p_peak)
                @printf("  %-17s %-7s %-7s dy_top = %.2f delta_s: U %.1e  W-U %.1e  p %s  (%d el)\n", tag, top, eq ? "Q8-eq" : "mixed",
                    dyt / ds, r.U, r.WmU, join(["$k $(@sprintf("%.1e", v))" for (k, v) in r.p], ", "), r.nel)
                if dyt < ds / 5
                    @test r.U < 0.01 && (eq ? r.WmU < 0.01 : true)
                    @test (eq ? r.p["2x2"] : r.p["nodes"]) < 0.01
                end
            end
        end
    end
    @testset "radial cavity: drained wall and draining liner" begin
        w = 2pi
        rg = regime(prod, w, 2.0, 1.0); ds = sqrt(2rg.c_h / w)
        liner = Elastic(E=2.6e10, nu=0.2, rho=2500.0)
        for (tag, lin) in (("unlined_drained_wall", nothing), ("draining_liner", liner)), eq in (false, true), dr in (ds / 2, ds / 10)
            r = radial_drained_run(prod, w; liner=lin, eq=eq, dr=dr)
            key = "radial_$(tag)_$(eq ? "Q8equal" : "mixed")_dr$(round(dr / ds; digits=2))delta"
            g11[key] = r
            @printf("  radial %-21s %-6s dr = %.2f delta_s: p %.1e  u_r %.1e  W-U %.1e %s\n", tag, eq ? "Q8-eq" : "mixed", dr / ds,
                r["p"], r["u_r"], r["WmU"], haskey(r, "N") ? @sprintf(" N %.1e", r["N"]) : "")
            if dr < ds / 5
                # mixed Q9/Q1: W - U is the Darcy flux of the piecewise-linear p, O(dr/delta_s) pointwise at a drained wall
                # (G2: W limited by grad p); recorded, gated for the equal-order element only
                @test r["p"] < 0.01 && r["u_r"] < 0.01 && (eq ? r["WmU"] < 0.01 : true)
                haskey(r, "N") && @test r["N"] < 0.01
            end
        end
    end
end
save_result("g11_drained", g11)
