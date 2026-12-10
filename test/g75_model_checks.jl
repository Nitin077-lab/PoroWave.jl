# G75 Model checks before the solve (`check_model`, `run_tunnel(...; checks=...)`).
# (a) wavenumbers of the check against the mode routines of the solver and against elementary formulas;
# (b) a model that follows the mesh rules raises no warning;
# (c) each check is triggered by a model that violates it, and only that check;
# (d) the checks do not change the solution; `checks = :error` refuses the model before assembly.
include(joinpath(@__DIR__, "common.jl"))
using SHA
bits(v) = bytes2hex(sha256(reinterpret(UInt8, vec(collect(v)))))
posroot(z) = (k = sqrt(complex(z)); real(k) < 0 ? -k : k)

g75 = Dict{String,Any}()
@testset "G75 model checks" begin
    soil = Biot(G=1e7, nu=0.3, n=0.35, rho_s=2650.0, rho_f=1000.0, alpha=0.95, M=1e8, kD=1e-3)
    liner = Elastic(E=2.6e9, nu=0.2, rho=2500.0)
    w = 2pi * 0.7
    meshkw = (R=2.0, h=6.0, tl=0.2, Nl=2, Nth=12, Ls=3.0, dr_wall=0.15, gr=1.25, gout=1.25, hmax=4.0,
              a=8.0, d=12.0, Lx=16.0, Ly=20.0, Lpml=12.0, Npml=16)
    pml_for(s, om) = P.design_body_pml(s, om; x0=16.0, y0=-20.0, L=12.0, attenuation=10.0, reach=0.0, order=2)
    inc_for(s, om) = P.vertical_body(s, om; kind=:SV, hydraulic=:sealed, amplitude=1e-4)
    setup(; s=soil, om=w, kw...) = P.run_tunnel(; soil=s, liner, omega=om, inc=inc_for(s, om), pml=pml_for(s, om), meshkw,
                                               ps=1e7, verbose=false, solve=false, kw...)

    @testset "wavenumbers" begin
        worst = 0.0
        for kD in (1e-1, 1e-3, 1e-7), tau in (1.0, 1.8), model in (:constant, :jkd), f in (0.2, 5.0, 200.0)
            m = Biot(G=1e7, nu=0.3, n=0.35, rho_s=2650.0, rho_f=1000.0, alpha=0.95, M=1e8, kD=kD, tau=tau, drag_model=model)
            om = 2pi * f; k = wave_numbers(m, om); pm = P.biot_pmodes(m, om)
            worst = max(worst, abs(k.kp1 - posroot(pm[1][1])) / abs(k.kp1), abs(k.kp2 - posroot(pm[2][1])) / abs(k.kp2),
                        abs(k.ks - posroot(P.biot_smode(m, om)[1])) / abs(k.ks))
        end
        @test worst < 1e-9
        e = wave_numbers(liner, w)
        @test e.ks ≈ w / sqrt(liner.G / liner.rho) && e.kp2 === nothing
        @test e.kp1 ≈ w / sqrt((P.lame(liner) + 2liner.G) / liner.rho)
        pf = Biot(G=1e7, nu=0.3, n=0.35, rho_s=2650.0, rho_f=1000.0, alpha=0.95, M=0.0, kD=1e-3)
        @test wave_numbers(pf, w).kp2 === nothing
        @test abs(wave_numbers(pf, w).kp1 - posroot(P.biot_pmodes(pf, w)[1][1])) / abs(wave_numbers(pf, w).kp1) < 1e-9
        inc0 = Biot(G=1e7, nu=0.3, n=0.35, rho_s=2650.0, rho_f=1000.0, alpha=1.0, invM=0.0, kD=1e-3)
        @test wave_numbers(inc0, w).kp1 == 0                          # incompressible constituents: infinite fast speed
        q = EQBiot(soil, 6e6, 0.08); kq = wave_numbers(q, w)
        @test imag(kq.ks) / real(kq.ks) > 0.07                        # hysteretic damping appears as attenuation
        g75["wavenumber_error"] = worst
    end

    @testset "a model that follows the rules is clean" begin
        r = setup(; checks=:report)
        c = r.model_check
        @test c.ok && isempty([f for f in c.findings if f.level === :warning])
        @test c.resolution.shear.n > 5 && c.boundary_zone !== nothing && all(row.attenuation > log(100) for row in c.boundary_zone.rows)
        g75["clean"] = Dict("shear_per_wavelength" => c.resolution.shear.n, "fast_per_wavelength" => c.resolution.fast.n,
                            "attenuation" => [row.attenuation for row in c.boundary_zone.rows])
        @test setup().model_check === nothing                          # default: off
    end

    kinds(c) = sort(unique([f.check for f in c.findings if f.level === :warning]))
    @testset "each violation is found" begin
        base = setup()
        # shear wave too short for the mesh (same mesh, 40 Hz); the boundary zone is designed for that frequency
        w2 = 2pi * 40.0
        c = check_model(base.mesh, base.mats, w2; pml=pml_for(soil, w2), hydraulics=Dict(:wall => :sealed, :surface => :sealed))
        @test !c.ok && :resolution in kinds(c) && c.resolution.elements_below.shear > 0
        g75["coarse"] = Dict("shear_per_wavelength" => c.resolution.shear.n, "kinds" => string.(kinds(c)))
        # free-draining wall in ground of low conductivity: drainage layer thinner than the first cell
        tight = Biot(G=1e7, nu=0.3, n=0.35, rho_s=2650.0, rho_f=1000.0, alpha=0.95, M=1e8, kD=1e-7)
        rt = setup(; s=tight, hyd_wall=:drained)
        c = check_model(rt.mesh, rt.mats, w; pml=pml_for(tight, w), hydraulics=Dict(:wall => :drained, :surface => :sealed))
        @test kinds(c) == [:drainage] && any(d -> d.set === :wall && d.ratio > 1, c.drainage)
        # the same wall, impermeable: a note, not a warning
        c2 = check_model(rt.mesh, rt.mats, w; pml=pml_for(tight, w), hydraulics=Dict(:wall => :sealed, :surface => :sealed))
        @test c2.ok && any(f -> f.level === :note && f.check === :drainage, c2.findings)
        g75["drainage"] = Dict("first_cell" => c.drainage[1].first_cell, "decay_length" => c.drainage[1].decay_length)
        # boundary zone with almost no attenuation
        weak = P.PML(16.0, -20.0, 12.0, 12.0, 0.01im, 2)
        c = check_model(base.mesh, base.mats, w; pml=weak, hydraulics=Dict(:wall => :sealed, :surface => :sealed))
        @test kinds(c) == [:boundary_zone]
        # boundary zone too coarse for its stretch
        strong = P.PML(16.0, -20.0, 12.0, 12.0, 2.0e4im, 2)
        c = check_model(base.mesh, base.mats, w; pml=strong, hydraulics=Dict(:wall => :sealed, :surface => :sealed))
        @test kinds(c) == [:boundary_zone] && any(row -> row.required_layers > row.layers, c.boundary_zone.rows)
        # the same zone with three elements only (resolution of a correctly designed stretch)
        coarse = P.run_tunnel(; soil, liner, omega=w, inc=inc_for(soil, w), pml=pml_for(soil, w), meshkw=(; meshkw..., Npml=3), ps=1e7,
                              verbose=false, solve=false, checks=:report).model_check
        @test kinds(coarse) == [:boundary_zone] && all(row -> row.required_layers > 3, coarse.boundary_zone.rows)
        g75["coarse_zone"] = Dict("required_layers" => [row.required_layers for row in coarse.boundary_zone.rows])
    end

    @testset "checks do not change the solution; :error refuses" begin
        common = (; soil, liner, omega=w, inc=inc_for(soil, w), pml=pml_for(soil, w), meshkw, ps=1e7, verbose=false)
        r0 = P.run_tunnel(; common...); r1 = P.run_tunnel(; common..., checks=:warn)
        @test bits(r0.x) == bits(r1.x) && r1.model_check.ok && r0.model_check === nothing
        w2 = 2pi * 40.0
        @test_throws P.ModelCheckError P.run_tunnel(; soil, liner, omega=w2, inc=inc_for(soil, w2), pml=pml_for(soil, w2), meshkw,
                                                    ps=1e7, verbose=false, checks=:error)
        @test_throws ArgumentError P.run_tunnel(; common..., checks=:strict)
        @test_throws ArgumentError check_model(r0.mesh, r0.mats, w; action=:stop)
    end
end
save_result("g75_model_checks", g75)
