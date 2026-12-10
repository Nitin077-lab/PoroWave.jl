# G5 Drained (zero-pressure) limit: unlined opening, h/R = 2 and 10, lambda/R = 500, vs TUSTRevised solution C
# (:drained). Paths: Biot with M = 0 (pressure-free, omega << omega_c), Biot with M/G = 1e-6 (sealed), and the
# single-phase elastic mode. Plus mesh/domain convergence and the same-mesh quasi-static check.
include(joinpath(@__DIR__, "tust_compare.jl"))

g5 = Dict{String,Any}()
@testset "G5 drained limit vs TUST" begin
    R = 2.0; LR = 500.0; kt = 2pi / (LR * R)
    S = TUST_SOIL
    soils = [("biot_M0", Biot(G=S.G, nu=S.nu, n=S.n, rho_s=tust_rho_s(), rho_f=S.rho_f, alpha=1.0, M=0.0, kD=1e-8)),
             ("biot_M1e-6G", Biot(G=S.G, nu=S.nu, n=S.n, rho_s=tust_rho_s(), rho_f=S.rho_f, alpha=1.0, M=1e-6 * S.G, kD=1e-8)),
             ("elastic", Elastic(G=S.G, nu=S.nu, rho=S.rho))]
    ux0 = P.tust_ux0(:drained, 0.3)[1]
    for hR in (2.0, 10.0)
        for (sname, soil) in soils
            hyd = :sealed
            w = omega_for_k(soil, kt; hydraulic=hyd)
            inc = rayleigh(soil, w; ux0=ux0, hydraulic=hyd)
            k = real(inc.k)
            meshes = sname == "biot_M0" ? [("base", limit_mesh(hR=hR)), ("fine", limit_mesh(hR=hR, Nth=96, dr_wall=R / 400)),
                                            ("wide", limit_mesh(hR=hR, sc=2.0))] : [("base", limit_mesh(hR=hR))]
            for (mname, mk) in meshes
                pml = design_pml(x0=mk.Lx, y0=-mk.Ly, L=mk.Lpml, k=k, xref=mk.Lx)
                res = P.run_tunnel(soil=soil, omega=w, inc=inc, meshkw=mk, pml=pml, hyd_surface=hyd, hyd_wall=hyd, verbose=false)
                c, _ = compare_with_tust(res.wall, :drained, k, S.G, R, hR)
                c["dofs"] = res.ndof; c["solve_s"] = res.times.solve
                c["mesh"] = mesh_report(res.mesh)
                soil isa Biot && (c["regime"] = regime(soil, w, R, LR * R))
                tag = "h$(Int(hR))_$(sname)_$(mname)"
                g5[tag] = c
                print_compare(@sprintf("h/R=%d %-12s %-5s dofs %d", Int(hR), sname, mname, res.ndof), c)
                @test gate_ok(c)
            end
        end
        # same-mesh quasi-static correction (TUST's own assumption) with the elastic element
        el = Elastic(G=S.G, nu=S.nu, rho=S.rho)
        w = omega_for_k(el, kt); inc = rayleigh(el, w; ux0=ux0)
        st = P.run_static_correction(soil=el, inc=inc, meshkw=limit_mesh(hR=hR, sc=4.0, hmax=16.0))
        cs, _ = compare_with_tust(st.wall, :drained, kt, S.G, R, hR)
        g5["h$(Int(hR))_static_same_element"] = cs
        print_compare(@sprintf("h/R=%d quasi-static same-element", Int(hR)), cs)
        @test all(d["err_own_peak"] < 0.01 for (kk, d) in cs if d isa Dict)
    end
end
save_result("g5_drained", g5)
