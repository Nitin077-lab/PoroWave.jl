# G6 Ideal undrained limit: aB = 1, 1/M = 0, small kD (omega << omega_c, chi_R << 1), sealed surface and wall,
# vs TUSTRevised :undrained (effective hoop stress, pore pressure, Delta d), h/R = 2 and 10, lambda/R = 500.
# Also (iii) compressible constituents (production aB, M) vs the drained-form solution with nu_u (total stress).
# NOTE: even with impermeable (sealed) boundaries the approach to the ideal limit is O(delta/R) = O(sqrt(chi_R)),
# not O(chi_R). Dynamic sealing imposes n*(W-U).normal=0, not dp/dn=0:
# fluid momentum gives dp/dn=omega^2*rho_f*U.normal for exp(-i*omega*t).
# A hydraulic boundary layer corrects mismatch with this dynamic condition.
# The gate uses delta/R << 1e-2; this comment does not change its historical results.
include(joinpath(@__DIR__, "tust_compare.jl"))

g6 = Dict{String,Any}()
@testset "G6 ideal undrained limit vs TUST" begin
    R = 2.0; LR = 500.0; kt = 2pi / (LR * R)
    S = TUST_SOIL
    uxu = P.tust_ux0(:undrained, 0.3)[1]
    for hR in (2.0, 10.0)
        for (tag, kD, mks) in (("kD1e-12", 1e-12, [("base", limit_mesh(hR=hR)), ("fine", limit_mesh(hR=hR, Nth=96, dr_wall=R / 400)),
                                                  ("wide", limit_mesh(hR=hR, sc=2.0))]),
                               ("kD1e-11", 1e-11, [("base", limit_mesh(hR=hR))]),
                               ("kD1e-10", 1e-10, [("base", limit_mesh(hR=hR))]),
                               ("kD1e-9", 1e-9, [("base", limit_mesh(hR=hR))]),
                               ("kD1e-8", 1e-8, [("base", limit_mesh(hR=hR))]),
                               ("kD1e-6", 1e-6, [("base", limit_mesh(hR=hR))]))
            soil = Biot(G=S.G, nu=S.nu, n=S.n, rho_s=tust_rho_s(), rho_f=S.rho_f, alpha=1.0, invM=0.0, kD=kD)
            w = omega_for_k(soil, kt; hydraulic=:sealed)
            inc = rayleigh(soil, w; ux0=uxu, hydraulic=:sealed)
            k = real(inc.k); rg = regime(soil, w, R, LR * R)
            for (mname, mk) in mks
                pml = design_pml(x0=mk.Lx, y0=-mk.Ly, L=mk.Lpml, k=k, xref=mk.Lx)
                res = P.run_tunnel(soil=soil, omega=w, inc=inc, meshkw=mk, pml=pml, hyd_surface=:sealed, hyd_wall=:sealed, verbose=false)
                c, _ = compare_with_tust(res.wall, :undrained, k, S.G, R, hR)
                c["dofs"] = res.ndof; c["solve_s"] = res.times.solve; c["regime"] = rg
                c["max_wall_relative_normal_flow_over_ur"] = maximum(abs.(res.wall.wr_minus_ur)) / maximum(abs.(res.wall.ur))
                g6["h$(Int(hR))_$(tag)_$(mname)"] = c
                print_compare(@sprintf("h/R=%d %s %-4s dofs %d  omega/omega_c %.1e chi_R %.1e delta/R %.1e", Int(hR), tag, mname, res.ndof,
                    rg.omega_over_omegac, rg.chi_R, rg.delta_over_R), c)
                tag == "kD1e-12" && @test gate_ok(c)
            end
        end
        # (iii) compressible constituents: production aB and M, small kD -> elastic with nu_u in total stress
        pc = Biot(G=S.G, nu=S.nu, n=S.n, rho_s=tust_rho_s(), rho_f=S.rho_f, alpha=production_material().alpha,
                  invM=production_material().invM, kD=1e-12)
        lu = P.lame(pc) + pc.alpha^2 / pc.invM; nuu = lu / (2(lu + pc.G))
        w = omega_for_k(pc, kt; hydraulic=:sealed)
        inc = rayleigh(pc, w; ux0=P.tust_ux0(:drained, nuu)[1], hydraulic=:sealed)
        k = real(inc.k); mk = limit_mesh(hR=hR)
        pml = design_pml(x0=mk.Lx, y0=-mk.Ly, L=mk.Lpml, k=k, xref=mk.Lx)
        res = P.run_tunnel(soil=pc, omega=w, inc=inc, meshkw=mk, pml=pml, verbose=false)
        c, _ = compare_with_tust(res.wall, :drained, k, S.G, R, hR; nu=nuu)
        c["nu_u"] = nuu
        g6["h$(Int(hR))_compressible_nu_u"] = c
        print_compare(@sprintf("h/R=%d compressible undrained vs drained-form nu_u = %.6f", Int(hR), nuu), c)
        @test gate_ok(c)
    end
end
save_result("g6_undrained", g6)
