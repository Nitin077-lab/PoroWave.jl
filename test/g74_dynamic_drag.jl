# G74 Frequency-dependent viscous drag (Johnson, Koplik and Dashen 1987), `Biot(...; drag_model=:jkd, MJ=1)`.
# The constant Darcy drag of the default model is valid for omega << omega_c = n g/(kD tau); above it the viscous
# boundary layer in the pores is thinner than the pore and the drag grows as sqrt(omega). In the frequency domain
# the correction is b(omega) = bD F(omega), F = sqrt(1 - i (MJ/2) omega/omega_c)  (time factor e^{-i omega t}).
# Checks:
#  (a) default model untouched: drag(m, w) is the Darcy number, element matrices and modes bitwise equal;
#  (b) wave modes against an independent derivation: u-w equations with the dynamic permeability
#      k(omega) = k0 / (F - i omega/omega_c), dispersion solved here without any PoroWave mode routine;
#  (c) limits: omega/omega_c -> 0 returns the Darcy modes; high-frequency slope of |F|;
#  (d) finite elements against the closed-form column and radial drained cavity at omega/omega_c = 0.1, 1, 10
#      (tau = 1 and 2), tolerance 1 % of the field peak as in G16;
#  (e) exact body wave of the JKD medium satisfies the field equations; planned assembly equals the triplet assembly;
#  (f) paths without a frequency (K, C, M operators, time integration, u-p inertia) refuse the model.
include(joinpath(@__DIR__, "common.jl"))
include(joinpath(@__DIR__, "closed_form_runs.jl"))
using SHA
bits(v) = bytes2hex(sha256(reinterpret(UInt8, vec(collect(v)))))

"Independent P1, P2 and S wavenumbers squared from the u-w form with dynamic permeability (no PoroWave mode code)."
function independent_modes(m, w)
    lam = 2m.G * m.nu / (1 - 2m.nu); Mb = 1 / m.invM
    H = lam + 2m.G + m.alpha^2 * Mb; C = m.alpha * Mb
    rho = (1 - m.n) * m.rho_s + m.n * m.rho_f; rf = m.rho_f
    wc = m.n * m.g / (m.kD * m.tau)
    F = m.drag_model === :jkd ? sqrt(1 - im * (m.MJ / 2) * w / wc) : 1.0 + 0im
    eta_over_k = (rf * m.g / m.kD) * (F - im * w / wc)          # eta / k(omega), k0 = kD eta / (rho_f g)
    mt = im * eta_over_k / w                                     # -grad p = -w^2 (rho_f u + mt wrel)
    a = H * Mb - C^2; b = -w^2 * (H * mt + Mb * rho - 2C * rf); c = w^4 * (rho * mt - rf^2)
    sq = sqrt(b^2 - 4a * c); q = abs(b + sq) >= abs(b - sq) ? -(b + sq) / 2 : -(b - sq) / 2
    kp = sort([q / a, c / q]; by=abs)
    (kp[1], kp[2], w^2 * (rho - rf^2 / mt) / m.G)
end

g74 = Dict{String,Any}()
@testset "G74 frequency-dependent drag (JKD)" begin
    @testset "default model untouched" begin
        m = production_material(kD=1e-1); mj = production_material(kD=1e-1, drag_model=:jkd)
        w = 3.0 * P.characteristic_omega(m)
        @test P.drag(m, w) === P.drag(m) && !P.dynamic_drag(m) && P.dynamic_drag(mj)
        @test P.drag(mj, 0.0) == P.drag(m)
        X = [0.0 1.0 1.1 0.0 0.5 1.05 0.55 0.0 0.52; 0.0 0.0 1.0 0.9 0.0 0.5 0.95 0.45 0.47]
        m0 = Biot(m.G, m.nu, m.n, m.rho_s, m.rho_f, m.alpha, m.invM, m.kD, m.g, m.tau)      # former positional constructor
        @test bits(P.element_matrix(X, m, w; ps=1e7)) == bits(P.element_matrix(X, m0, w; ps=1e7))
        @test P.element_matrix(X, mj, w; ps=1e7) != P.element_matrix(X, m, w; ps=1e7)
    end

    @testset "modes against the independent u-w dispersion" begin
        worst = 0.0; rows = Any[]
        for tau in (1.0, 2.0), MJ in (0.5, 1.0, 2.0), ratio in (1e-3, 0.1, 1.0, 10.0, 100.0), model in (:constant, :jkd)
            m = production_material(kD=1e-1, tau=tau, drag_model=model, MJ=MJ)
            w = ratio * P.characteristic_omega(m)
            ref = independent_modes(m, w)
            pm = P.biot_pmodes(m, w); ks = P.biot_smode(m, w)[1]
            e = maximum(abs(a - b) / abs(b) for (a, b) in zip((pm[1][1], pm[2][1], ks), ref))
            worst = max(worst, e)
            model === :jkd && MJ == 1 && push!(rows, Dict("tau" => tau, "ratio" => ratio, "error" => e,
                "c_slow" => w / real(sqrt(ref[2])), "c_fast" => w / real(sqrt(ref[1])), "c_shear" => w / real(sqrt(ref[3]))))
        end
        @printf("  modes vs independent dispersion: worst relative error %.1e\n", worst)
        @test worst < 1e-10
        g74["modes"] = Dict("worst_relative_error" => worst, "rows" => rows)
    end

    @testset "limits" begin
        m = production_material(kD=1e-1); mj = production_material(kD=1e-1, drag_model=:jkd)
        wc = P.characteristic_omega(m)
        lo = maximum(abs(a[1] - b[1]) / abs(a[1]) for (a, b) in zip(P.biot_pmodes(m, 1e-6wc), P.biot_pmodes(mj, 1e-6wc)))
        @test lo < 1e-5                                             # Darcy limit
        F(r) = P.drag(mj, r * wc) / P.drag(m)
        @test abs(abs(F(1e6)) / sqrt(1e6 / 2) - 1) < 1e-5           # boundary-layer limit |F| -> sqrt(MJ w / (2 wc))
        @test imag(F(1.0)) < 0 && real(F(1.0)) > 1                  # more drag, and an added-mass part of the right sign
        # slow wave: more attenuation per wavelength than with Darcy drag once omega > omega_c
        att(mm, r) = (k = sqrt(P.biot_pmodes(mm, r * wc)[2][1]); real(k) < 0 && (k = -k); imag(k) / real(k))
        @test att(mj, 10.0) > att(m, 10.0)
        g74["limits"] = Dict("darcy_limit" => lo, "slow_attenuation_ratio_w10" => att(mj, 10.0) / att(m, 10.0))
    end

    @testset "finite elements against closed forms" begin
        liner = Elastic(E=26e9, nu=0.2, rho=2500.0)
        for tau in (1.0, 2.0), ratio in (0.1, 1.0, 10.0)
            m = production_material(kD=1e-1, tau=tau, drag_model=:jkd)
            w = ratio * P.characteristic_omega(m)
            kslow = sqrt(P.biot_pmodes(m, w)[2][1]); real(kslow) < 0 && (kslow = -kslow)
            lam_s = 2pi / real(kslow); hmax = min(0.5, lam_s / 24); dy = min(0.01, hmax / 5)
            tag = @sprintf("tau%g_w%g", tau, ratio); rec = Dict{String,Any}("omega" => w, "lambda_slow" => lam_s, "hmax" => hmax)
            for top in (:drained, :sealed)
                r = column_run(m, w, 20.0; top=top, dy_top=dy, hmax=hmax)
                rec["column_$top"] = Dict("U" => r.U, "p" => r.p["nodes"], "nel" => r.nel)
                @printf("    %s column %-8s U %.1e  p %.1e  (%d el)\n", tag, top, r.U, r.p["nodes"], r.nel)
                @test r.U < 1e-2 && r.p["nodes"] < 1e-2
            end
            for (lname, ln) in (("unlined", nothing), ("liner", liner))
                r = radial_drained_run(m, w; Nth=16, dr=dy, hcap=hmax, liner=ln)
                rec["radial_$lname"] = r
                @printf("    %s radial %-8s u_r %.1e  p %.1e%s\n", tag, lname, r["u_r"], r["p"], haskey(r, "N") ? @sprintf("  N %.1e", r["N"]) : "")
                @test r["u_r"] < 1e-2 && r["p"] < 1e-2
                haskey(r, "N") && @test r["N"] < 1e-2
            end
            g74[tag] = rec
        end
    end

    @testset "body wave and planned assembly" begin
        m = production_material(kD=1e-1, tau=1.5, drag_model=:jkd); w = 2.0 * P.characteristic_omega(m)
        for kind in (:fastP, :SV)
            inc = P.vertical_body(m, w; kind=kind, hydraulic=:sealed, amplitude=1e-4)
            @test inc.residual < 1e-9
        end
        mesh = P.rect_mesh(0.0, 2.0, -2.0, 0.0, 4, 4)
        dm = P.build_dofs(mesh, Any[m])
        A0 = P.assemble(mesh, dm, Any[m], w; ps=1e7)
        A1 = P.assemble(mesh, dm, Any[m], w; ps=1e7, plan=AssemblyPlan(mesh, dm, Any[m]))
        @test A0.colptr == A1.colptr && rowvals(A0) == rowvals(A1) && bits(nonzeros(A0)) == bits(nonzeros(A1))
    end

    @testset "paths without a frequency refuse the model" begin
        mj = production_material(kD=1e-1, drag_model=:jkd)
        X = [0.0 1.0 1.0 0.0 0.5 1.0 0.5 0.0; 0.0 0.0 1.0 1.0 0.0 0.5 1.0 0.5]
        @test_throws ArgumentError P.element_KCM(hcat(X, [0.5, 0.5]), mj)
        @test_throws ArgumentError P.element_KCM(X, P.UWQ8(mj))
        @test_throws ArgumentError production_material(kD=1e-1, drag_model=:jkd, inertia=:up)
        @test_throws ArgumentError production_material(kD=1e-1, drag_model=:biot)
        @test_throws ArgumentError production_material(kD=1e-1, drag_model=:jkd, MJ=0.0)
    end
end
save_result("g74_dynamic_drag", g74)
