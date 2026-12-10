# G78 Free field of layered ground under an inclined plane wave (`LayeredGround`, `layered_wave`).
# (a) no layers, and layers of the half-space material: the exact half-space solution `oblique_body`;
# (b) one elastic layer on an elastic half-space, vertical SV: the textbook closed form;
# (c) energy: in lossless ground the upward energy flux is the same at every depth (elastic layers; saturated layers
#     without drag and with different porosities; a single-phase layer above the water table), for P and SV at
#     several angles;
# (d) every interface condition, evaluated on both sides from the returned field;
# (e) vertical SV in a saturated equivalent-linear column against the finite element column `column_solve`;
# (f) water table: a vanishing single-phase cover gives the half-space with a free-draining surface;
# (g) thick layers of low conductivity (slow-wave decay length far below the layer thickness): no overflow.
include(joinpath(@__DIR__, "common.jl"))

g78 = Dict{String,Any}()
relerr(a, b) = maximum(abs.(collect(a) .- collect(b))) / max(maximum(abs.(collect(b))), 1e-300)
@testset "G78 layered free field" begin
    soil = production_material(kD=1e-3)
    stiff = Biot(G=4e7, nu=0.28, n=0.30, rho_s=2650.0, rho_f=1000.0, alpha=0.9, M=2e9, kD=1e-4)
    rock = Elastic(E=5e9, nu=0.25, rho=2400.0); cover = Elastic(E=6e7, nu=0.3, rho=1800.0)
    pfree = Biot(G=1e7, nu=0.3, n=0.35, rho_s=2650.0, rho_f=1000.0, alpha=0.95, M=0.0, kD=1e-3)
    w = 2pi * 4.0
    pts = [(0.0, 0.0), (1.3, -0.4), (-2.0, -3.0), (5.0, -11.0), (0.7, -25.0)]

    @testset "half-space limits" begin
        worst = 0.0
        for m in (soil, rock, pfree), kind in (:fastP, :SV), ang in (0.0, 0.35, 0.9, 1.3), hyd in (:impermeable, :free_draining),
            slow in (:real, :homogeneous)
            ref = P.oblique_body(m, w; kind, angle=ang, hydraulic=hyd, amplitude=1.0, slowness=slow)
            for (thick, mats) in ((Float64[], Any[m]), ([2.0, 5.5, 4.5], Any[m, m, m, m]))
                lw = layered_wave(LayeredGround(thick, mats; surface=hyd), w; kind, angle=ang, slowness=slow)
                H = sum(thick; init=0.0)
                qi = P.vertical_wavenumber(P.layer_mode_constants(m, w, kind)[1], lw.kx)
                c = exp(im * qi * H)                                  # incident amplitude referred to the origin
                fa = [field(lw, x, y) for (x, y) in pts]; fb = [field(ref, x, y) for (x, y) in pts]
                cat(f, key) = vcat([collect(getproperty(v, key)) for v in f]...)
                sref = maximum(abs, cat(fb, :st))
                worst = max(worst, relerr(cat(fa, :U), c .* cat(fb, :U)), maximum(abs.(cat(fa, :st) .- c .* cat(fb, :st))) / sref)
                m isa Biot && (worst = max(worst, relerr(cat(fa, :relative), c .* cat(fb, :relative))))
                m isa Biot && !P.pressure_free(m) && (worst = max(worst, maximum(abs(a.p - c * b.p) for (a, b) in zip(fa, fb)) / sref))
            end
        end
        @printf("  half-space limits: worst relative difference %.1e\n", worst)
        @test worst < 1e-8
        g78["half_space"] = worst
    end

    @testset "elastic layer on elastic half-space, vertical SV" begin
        worst = 0.0
        for H in (3.0, 12.0, 40.0), f in (0.5, 3.0, 9.0)
            om = 2pi * f; lw = layered_wave(LayeredGround([H], Any[cover, rock]), om; kind=:SV)
            k1 = om / sqrt(cover.G / cover.rho); k2 = om / sqrt(rock.G / rock.rho); al = cover.G * k1 / (rock.G * k2)
            C = 2 / (cos(k1 * H) - im * al * sin(k1 * H))
            for y in (0.0, -0.3H, -H)
                worst = max(worst, abs(field(lw, 0.0, y).U[1] - C * cos(k1 * y)) / abs(C))
            end
        end
        @printf("  elastic layer closed form: worst error %.1e\n", worst)
        @test worst < 1e-10
        g78["elastic_layer"] = worst
    end

    nodrag(m) = Biot(m.G, m.nu, m.n, m.rho_s, m.rho_f, m.alpha, m.invM, Inf, m.g, m.tau)
    profiles = Dict(
        "elastic layers" => LayeredGround([4.0, 9.0, 6.0], Any[cover, Elastic(E=2e8, nu=0.33, rho=1900.0), Elastic(E=9e8, nu=0.28, rho=2100.0), rock]),
        "saturated layers, no drag" => LayeredGround([5.0, 8.0], Any[nodrag(soil), nodrag(stiff), nodrag(Biot(G=3e8, nu=0.25, n=0.2, rho_s=2700.0, rho_f=1000.0, alpha=0.8, M=5e9, kD=1.0))]; surface=:free_draining),
        "saturated layers, impermeable surface" => LayeredGround([5.0, 8.0], Any[nodrag(soil), nodrag(stiff), nodrag(stiff)]; surface=:impermeable),
        "cover above the water table" => LayeredGround([3.0, 10.0], Any[cover, nodrag(soil), nodrag(stiff)]),
        "saturated on rock" => LayeredGround([7.0], Any[nodrag(soil), rock]; contact=:impermeable))
    @testset "energy flux in lossless ground" begin
        worst = 0.0
        for (name, g) in profiles, kind in (:fastP, :SV), ang in (0.0, 0.3, 0.8)
            lw = layered_wave(g, w; kind, angle=ang)
            ys = vcat([[g.tops[j] - 1e-6, (g.tops[j] + g.tops[j+1]) / 2, g.tops[j+1] + 1e-6] for j in 1:length(g.tops)-1]..., g.tops[end] - 1e-6, g.tops[end] - 7.0)
            fl = [P.vertical_energy_flux(lw, 0.4, y) for y in ys]
            scale = maximum(abs, [P.vertical_energy_flux(lw, 0.4, g.tops[end] - 1.0), w^3 * 1e3 * 1e-0])
            inflow = let m = g.mats[end], q = lw.modes[end][end]      # flux of the incident wave alone
                s = P.mode_state(m, q, g.tops[end]); n = P.layer_porosity(m)
                real(-(s.st[3] * conj(-im * w * s.U[1]) + s.st[2] * conj(-im * w * s.U[2])) + s.p * n * conj(-im * w * s.rel[2])) / 2
            end
            worst = max(worst, (maximum(fl) - minimum(fl)) / abs(inflow))
        end
        @printf("  energy flux: largest variation with depth / incident flux %.1e\n", worst)
        @test worst < 1e-8
        g78["energy_flux"] = worst
    end

    @testset "interface and surface conditions" begin
        worst = 0.0
        lossy = Dict("saturated layers" => LayeredGround([5.0, 8.0, 2.5], Any[EQBiot(soil, 6e6, 0.06), stiff, EQBiot(stiff, 3e7, 0.03), stiff]),
                     "cover, water table, rock" => LayeredGround([3.0, 10.0], Any[cover, soil, rock]),
                     "pressure-free over saturated" => LayeredGround([4.0], Any[pfree, soil]; contact=:impermeable))
        for g in vcat(collect(values(profiles)), collect(values(lossy))), kind in (:fastP, :SV), ang in (0.0, 0.5, 1.1)
            lw = layered_wave(g, w; kind, angle=ang); nl = length(g.mats)
            hasp(m) = length(P.layer_kinds(m)) == 3
            sref = maximum(abs, field(lw, 0.0, g.tops[end] - 0.5).st); uref = maximum(abs, field(lw, 0.0, g.tops[end] - 0.5).U)
            top = field(lw, 0.3, 0.0; layer=1)
            worst = max(worst, abs(top.st[2]) / sref, abs(top.st[3]) / sref)
            hasp(g.mats[1]) && (worst = max(worst, g.surface === :sealed ? abs(top.relative[2]) / uref : abs(top.p) / sref))
            for j in 1:nl-1
                y = g.tops[j+1]; a = field(lw, 0.3, y; layer=j); b = field(lw, 0.3, y; layer=j + 1); ma = g.mats[j]; mb = g.mats[j+1]
                worst = max(worst, relerr(a.U, b.U) * maximum(abs, b.U) / uref, abs(a.st[2] - b.st[2]) / sref, abs(a.st[3] - b.st[3]) / sref)
                if hasp(ma) && hasp(mb)
                    worst = max(worst, abs(a.p - b.p) / sref, abs(ma.n * a.relative[2] - mb.n * b.relative[2]) / uref)
                else
                    for (f, m) in ((a, ma), (b, mb))
                        hasp(m) && (worst = max(worst, g.contact === :sealed ? abs(f.relative[2]) / uref : abs(f.p) / sref))
                    end
                end
            end
            worst = max(worst, lw.residual)
        end
        @printf("  interface and surface conditions: worst scaled violation %.1e\n", worst)
        @test worst < 1e-8
        g78["conditions"] = worst
    end

    @testset "saturated equivalent-linear column against the finite element column" begin
        yl = collect(0.0:-0.5:-20.0); nl = length(yl) - 1
        mats = Any[EQBiot(soil, (0.45 + 0.5i / nl) * soil.G, 0.08 - 0.05i / nl) for i in 1:nl]
        col = P.BiotColumn(yl, 1, mats, soil)
        g = LayeredGround(fill(0.5, nl), vcat(mats, Any[soil]))
        worst = 0.0
        for f in (0.5, 2.0, 5.0)
            om = 2pi * f; cs = P.column_solve(col, om; control=:outcrop); lw = layered_wave(g, om; kind=:SV)
            a = [field(lw, 0.0, y).U[1] for y in cs.levels]
            worst = max(worst, relerr(a ./ a[1], cs.Ux ./ cs.Ux[1]))
        end
        @printf("  saturated column, shape of Ux(y) against the finite element column: %.1e\n", worst)
        @test worst < 1e-3
        g78["column"] = worst
    end

    @testset "water table limit and thick tight layers" begin
        worst = 0.0
        for kind in (:fastP, :SV), ang in (0.0, 0.6)
            lw = layered_wave(LayeredGround([1e-7], Any[Elastic(E=6e7, nu=0.3, rho=1.0), soil]), w; kind, angle=ang)
            ref = P.oblique_body(soil, w; kind, angle=ang, hydraulic=:free_draining, slowness=:real)
            for (x, y) in pts[2:end]
                a = field(lw, x, y); b = field(ref, x, y)
                worst = max(worst, relerr(a.U, b.U), abs(a.p - b.p) / maximum(abs, b.st))
            end
        end
        @printf("  vanishing cover against the free-draining half-space: %.1e\n", worst)
        @test worst < 1e-5
        tight = production_material(kD=1e-9)
        lw = layered_wave(LayeredGround([50.0, 80.0], Any[tight, EQBiot(tight, 8e6, 0.04), stiff]), 2pi * 10.0; kind=:fastP, angle=0.4)
        ell = 1 / imag(wave_numbers(tight, 2pi * 10.0).kp2)
        @test lw.residual < 1e-9 && all(isfinite, field(lw, 0.0, -49.9).U) && ell < 1e-2
        g78["water_table_limit"] = worst; g78["tight_layers"] = Dict("residual" => lw.residual, "slow_decay_length" => ell)
    end
end
save_result("g78_layered_free_field", g78)
