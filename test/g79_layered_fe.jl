# G79 Layered ground under inclined waves in the finite element model: the free field of `layered_wave` enters a
# layered model without an opening through the reduced-domain method. If the wave input, the element matrices of
# every layer and the interface treatment are consistent, the model reproduces the free field inside the box and
# leaves nothing outside it (no scattered field). Saturated equivalent-linear layers of different stiffness and
# damping on a stiffer half-space; vertical and inclined SV and P waves.
include(joinpath(@__DIR__, "common.jl"))

g79 = Dict{String,Any}()
@testset "G79 layered free field in the finite element model" begin
    rows = collect(-1.0:-1.0:-19.0)
    meshkw = P.eq_mesh_kwargs(; R=0.0, a=8.0, d=10.0, Lx=14.0, Ly=20.0, Lpml=10.0, Npml=10, hmax=1.0, yrows=rows,
                              hydraulics=Dict(:surface => :sealed))
    function model(kD)
        base = Biot(G=6e7, nu=0.3, n=0.35, rho_s=2650.0, rho_f=1000.0, alpha=0.97, M=4e9, kD=kD)
        top = Biot(G=1.5e7, nu=0.3, n=0.35, rho_s=2650.0, rho_f=1000.0, alpha=0.99, M=4e9, kD=kD)
        md0 = P.fd_model(; soil=base, liner=nothing, meshkw, hydraulics=Dict(:surface => :sealed))
        yl = P.mesh_ylines(md0); nl = length(yl) - 1
        # three strata: soft and damped near the surface, stiffer below, the base material from 14 m
        stratum(i) = (z = -(yl[i] + yl[i+1]) / 2; z < 5 ? EQBiot(top, 0.7 * top.G, 0.06) : z < 14 ? EQBiot(top, 1.8 * top.G, 0.03) : base)
        col = P.BiotColumn(yl, 1, Any[stratum(i) for i in 1:nl], base)
        (; md=P.set_layered(md0, col), g=LayeredGround(col; surface=:impermeable))
    end
    function errors(md, inc, om)
        mesh = md.mesh; dm = md.dm
        physical = [k for k in 1:size(mesh.X, 2) if abs(mesh.X[1, k]) <= 14.0 + 1e-9 && mesh.X[2, k] >= -20.0 - 1e-9]
        x = P.fd_solve(md, om, inc)
        fl = Dict(k => field(inc, mesh.X[1, k], mesh.X[2, k]) for k in physical)
        uref = maximum(norm(f.U) for f in values(fl)); pref = maximum(abs(f.p) for f in values(fl)); sref = maximum(maximum(abs, f.st) for f in values(fl))
        eint = eext = epr = 0.0
        for k in physical
            u = [x[dm.U[1, k]], x[dm.U[2, k]]]
            if md.inint[k]
                eint = max(eint, norm(u .- fl[k].U) / uref)
                dm.P[k] > 0 && (epr = max(epr, abs(x[dm.P[k]] * md.ps - fl[k].p)))
            else
                eext = max(eext, norm(u) / uref)
            end
        end
        # pore pressure error relative to its own peak, and to the peak stress (an SV wave has little pore pressure)
        (; U=eint, outside=eext, p=pref > 1e-9 * sref ? epr / pref : 0.0, p_over_stress=epr / sref)
    end
    cases = ((:SV, 0.0, 2.0), (:SV, 0.35, 2.0), (:fastP, 0.5, 2.0), (:SV, 0.2, 5.0), (:fastP, 0.0, 5.0))
    # (1) drainage layers at the contacts resolved by the 1 m rows (kD = 1e-2 m/s)
    m1 = model(1e-2)
    for (kind, ang, f) in cases
        om = 2pi * f; inc = layered_wave(m1.g, om; kind, angle=ang); e = errors(m1.md, inc, om)
        c = check_model(m1.md, om; hydraulics=Dict(:surface => :sealed))
        @printf("  kD 1e-2  %-5s angle %.2f rad, %.0f Hz: inside U %.1e p %.1e (%.1e of the peak stress), outside %.1e; %d of %d contacts unresolved\n",
                kind, ang, f, e.U, e.p, e.p_over_stress, e.outside, c.interfaces.unresolved, c.interfaces.count)
        @test e.U < 1e-2 && e.outside < 1e-2 && e.p < 2e-2
        g79[@sprintf("kD1e-2_%s_%.2f_%gHz", kind, ang, f)] = Dict(pairs(e))
    end
    # (2) the same strata at kD = 1e-4 m/s: the drainage layers at the contacts are thinner than the rows. The
    #     displacements are unaffected; the pore pressure at the contacts is not resolved, and check_model says so.
    m2 = model(1e-4)
    for (kind, ang, f) in cases
        om = 2pi * f; inc = layered_wave(m2.g, om; kind, angle=ang); e = errors(m2.md, inc, om)
        c = check_model(m2.md, om; hydraulics=Dict(:surface => :sealed))
        @printf("  kD 1e-4  %-5s angle %.2f rad, %.0f Hz: inside U %.1e p %.1e (%.1e of the peak stress), outside %.1e; %d of %d contacts unresolved\n",
                kind, ang, f, e.U, e.p, e.p_over_stress, e.outside, c.interfaces.unresolved, c.interfaces.count)
        @test e.U < 1e-2 && e.outside < 1e-2          # the pore pressure error is recorded, not gated: the model is flagged
        @test c.interfaces.unresolved > 0 && any(x -> x.level === :note && x.check === :drainage && occursin("contacts", x.message), c.findings)
        g79[@sprintf("kD1e-4_%s_%.2f_%gHz", kind, ang, f)] = Dict(pairs(e))
    end
end
save_result("g79_layered_fe", g79)
