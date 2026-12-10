# G9 Lined tunnel, quasi-static limits. Liner E_l = 26 GPa (E_l/E_d = 100), nu_l = 0.2, t/R = 0.05, bonded,
# impermeable; R = 2 m, lambda/R = 500, h/R = 2 and 10; drained (elastic) and ideal undrained (aB = 1, 1/M = 0,
# kD = 1e-12, sealed). References:
#  (A) new coupled quasi-static reference: TUSTRevised solution-C ground compliance + exact annulus modal stiffness
#      (src/lined_reference.jl; checked: weak-liner limit = unlined C to 1e-12, Lame n = 0 annulus);
#  (B) existing estimate rayleigh/liner/analytical.py (frozen phase, first-order depth loading; annulus and thin ring):
#      reported for context; its loading approximation is ~0.5 % (normal terms) and ~14 % (shear terms) per the
#      solution document Table (TUST two-term loading), so it is not used as a gate for the shear terms.
include(joinpath(@__DIR__, "tust_compare.jl"))
include(joinpath(ROOT, "src", "lined_reference.jl"))

const LEST = joinpath(RESULTS, "liner_estimate_ref.json")
const PYEXE9 = REFERENCE_PYTHON
isfile(LEST) || run(`$PYEXE9 -I $(joinpath(ROOT, "scripts", "liner_estimate.py")) $LEST`)

"FE liner resultants for one family (normalized), on the uniform angle grid from the right springline."
function fe_lined(soil, liner, mode, hR; R=2.0, LR=500.0, Nl=4, mk_extra=(;))
    kt = 2pi / (LR * R)
    w = omega_for_k(soil, kt; hydraulic=:sealed)
    inc = rayleigh(soil, w; ux0=P.tust_ux0(mode, 0.3)[1], hydraulic=:sealed)
    k = real(inc.k)
    mk = merge(limit_mesh(hR=hR), (tl=0.05R, Nl=Nl), mk_extra)
    pml = design_pml(x0=mk.Lx, y0=-mk.Ly, L=mk.Lpml, k=k, xref=mk.Lx)
    res = P.run_tunnel(soil=soil, liner=liner, omega=w, inc=inc, meshkw=mk, pml=pml, hyd_surface=:sealed, hyd_wall=:sealed, verbose=false)
    lf = res.liner; G = soil.G
    # wall pore pressure on the uniform grid (wall nodes start at -pi/4; reorder to start at 0)
    th_w = mod.(res.wall.theta, 2pi); ord = sortperm(th_w)
    (; theta=lf.theta, N=lf.N ./ (k * G * R), M=lf.M ./ (k * G * R^2), p=res.wall.p[ord] ./ (k * G), k, ndof=res.ndof)
end

# Errors reported for each quantity: the normal-family error and the unrotated shear-family errors (own peak and
# envelope), all at fixed phase, and the phase-adjusted shear-family own-peak error "shear_err_own_phase_removed",
# after a fitted global phase "phase_eps" (least-squares rotation of the FE curve onto the reference shear family;
# the lag is O((kR)^2), Table 5 of the paper). All are stored; the fine-mesh criterion uses the normal own-peak
# error, the unrotated shear envelope error and the phase-adjusted shear own-peak error.
function metrics(fe, refN, refS, mode)
    f = P.normal_shear(fe, mode)
    env = maximum(sqrt.(refN .^ 2 .+ refS .^ 2))
    Sr = mode === :drained ? refS .- im .* refN : refN .- im .* refS
    cfit = dot(Sr, fe) / dot(Sr, Sr); eps = angle(cfit)
    fr = P.normal_shear(fe .* cis(-eps), mode)
    Dict("normal_err_own" => maximum(abs.(f.normal .- refN)) / maximum(abs.(refN)),
         "shear_err_own" => maximum(abs.(f.shear .- refS)) / maximum(abs.(refS)),
         "shear_err_own_phase_removed" => maximum(abs.(fr.shear .- refS)) / maximum(abs.(refS)),
         "normal_err_envelope" => maximum(abs.(f.normal .- refN)) / env, "shear_err_envelope" => maximum(abs.(f.shear .- refS)) / env,
         "phase_eps" => eps, "peak_normal" => maximum(abs.(refN)), "peak_shear" => maximum(abs.(refS)))
end

g9 = Dict{String,Any}()
@testset "G9 lined tunnel quasi-static limits" begin
    R = 2.0; kro = 2pi / 500
    S = TUST_SOIL
    liner = Elastic(E=26e9, nu=0.2, rho=2500.0)
    Er = liner.G * 2 * (1 + liner.nu) / S.G      # E_l / G = 260
    @testset "annulus port: Lame n = 0" begin
        E, nu, t = 1.0, 0.2, 0.05
        ri = 1 - t; lamA = -1 * 1 / (1 - ri^2); lamB = -1 * ri^2 / (1 - ri^2)     # outer pressure p = 1, R = 1
        ur = (1 + nu) / E * ((1 - 2nu) * lamA * 1 + lamB / 1)
        K0 = annulus_K(0, nu, t)
        srr = (E / 1) * (K0*[ur, 0])[1]
        g9["lame_n0_rel_err"] = abs(srr + 1)
        @test abs(srr + 1) < 1e-10
    end
    for (mode, soil) in ((:drained, Elastic(G=S.G, nu=S.nu, rho=S.rho)),
                         (:undrained, Biot(G=S.G, nu=S.nu, n=S.n, rho_s=tust_rho_s(), rho_f=S.rho_f, alpha=1.0, invM=0.0, kD=1e-12)))
        for hR in (2.0, 10.0)
            refs = Dict(br => lined_reference(mode, 0.3, hR, kro, br; E_ratio=Er, nu_l=0.2, toR=0.05, Lm=20, M=128) for br in (:normal, :shear))
            # the liner thrust converges as O(h^2) in the circumferential size (curved Q9, R/t = 20): Nth = 128 and 192
            for (mname, Nl, extra) in (("Nth64", 4, (;)), ("base", 4, (Nth=128,)), ("fine", 4, (Nth=192, dr_wall=R / 400)))
                fe = fe_lined(soil, liner, mode, hR; Nl=Nl, mk_extra=extra)
                # interpolate the reference (Fourier) on the FE angles if grids differ
                th = fe.theta
                interp(v) = (Mv = length(v); ns = -Mv÷2+1:Mv÷2;
                    c_ = Dict(n => sum(v[j] * cis(-n * 2pi * (j - 1) / Mv) for j in 1:Mv) / Mv for n in ns);
                    [real(sum(c_[n] * cis(n * t) for n in ns)) for t in th])
                rec = Dict{String,Any}("dofs" => fe.ndof)
                for (q, fev) in (("N", fe.N), ("M", fe.M))
                    rN = interp(getfield(refs[:normal], Symbol(q))); rS = interp(getfield(refs[:shear], Symbol(q)))
                    rec[q] = metrics(fev, rN, rS, mode)
                end
                if mode === :undrained
                    thp = [2pi * (j - 1) / length(fe.p) for j in 1:length(fe.p)]
                    interp2(v) = (Mv = length(v); ns = -Mv÷2+1:Mv÷2;
                        c_ = Dict(n => sum(v[j] * cis(-n * 2pi * (j - 1) / Mv) for j in 1:Mv) / Mv for n in ns);
                        [real(sum(c_[n] * cis(n * t) for n in ns)) for t in thp])
                    rec["p_wall"] = metrics(fe.p, interp2(refs[:normal].p), interp2(refs[:shear].p), mode)
                end
                g9["$(mode)_h$(Int(hR))_$(mname)"] = rec
                for q in sort([q for q in keys(rec) if rec[q] isa Dict])
                    d = rec[q]
                    @printf("  %-9s h/R=%-2d %-4s %-6s normal err/own %.2e | shear err/own %.2e (phase-removed %.2e) | err/envelope %.2e %.2e | peaks %.4g %.4g\n",
                        mode, Int(hR), mname, q, d["normal_err_own"], d["shear_err_own"], d["shear_err_own_phase_removed"],
                        d["normal_err_envelope"], d["shear_err_envelope"], d["peak_normal"], d["peak_shear"])
                    # Fine-mesh criterion: normal own-peak, unrotated shear envelope and phase-adjusted shear own-peak errors (see metrics).
                    mname == "fine" && @test d["normal_err_own"] < 0.01 && d["shear_err_envelope"] < 0.01 && d["shear_err_own_phase_removed"] < 0.01
                end
            end
        end
    end
    @testset "context: existing estimate (liner/analytical.py), drained h/R = 2" begin
        est = JSON3.read(read(LEST, String))
        A = est.case.wave.A; k = est.case.wave.k; G = est.case.G_Pa
        refs = Dict(br => lined_reference(:drained, 0.3, 2.0, kro, br; E_ratio=Er, nu_l=0.2, toR=0.05, Lm=20, M=128) for br in (:normal, :shear))
        for br in ("normal", "shear"), lr in ("annulus", "thin_ring")
            e = est[Symbol("$(br)_$(lr)")]
            Ne = collect(e.N) ./ (A * k * G * R); Me = collect(e.M) ./ (A * k * G * R^2)
            r = refs[Symbol(br)]
            dN = maximum(abs.(Ne .- r.N)) / maximum(abs.(r.N)); dM = maximum(abs.(Me .- r.M)) / maximum(abs.(r.M))
            # liner/analytical.py uses phase = normal_phase + pi/2 for the shear terms, i.e. pi (drained): sign opposite to TUST
            sN = maximum(abs.(-Ne .- r.N)) / maximum(abs.(r.N)); sM = maximum(abs.(-Me .- r.M)) / maximum(abs.(r.M))
            g9["existing_estimate_$(br)_$(lr)_vs_coupledC"] = Dict("N_diff_rel" => dN, "M_diff_rel" => dM, "N_diff_rel_sign_flipped" => sN, "M_diff_rel_sign_flipped" => sM)
            @printf("  existing estimate (%s, %-9s) vs coupled C reference: N %.2e, M %.2e | with sign flip: N %.2e, M %.2e (relative to own peak)\n", br, lr, dN, dM, sN, sM)
        end
    end
end
save_result("g9_lined", g9)
