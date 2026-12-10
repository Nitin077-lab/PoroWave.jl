# G10 Liner with bilateral full-slip interface (A1): normal displacement continuity, zero shear traction, no
# opening (liner nodes duplicated, U_liner = (U_soil.n) n + u_t t with a free tangential unknown), impermeable.
# Reference: src/lined_reference.jl with interface = :slip (TUSTRevised solution-C ground coupled to the annulus
# loaded by radial traction only: s_rt = 0 per mode). Reference checks: weak-liner limit = unlined C; soil-side
# shear traction at the wall = 0; slip vs bonded differ (shear transfer matters).
# Case as G9: E_l = 26 GPa, nu_l = 0.2, t/R = 0.05, R = 2 m, lambda/R = 500, h/R = 2, 10, drained and ideal
# undrained (k_D = 1e-12). Quantities: thrust N, moment M (Barlow-point recovery), soil wall hoop stress (total),
# wall pore pressure (undrained). Families whose peak is < 1 % of the envelope (the full-slip shear-family thrust,
# ~4 (kR)^2 x envelope: no shear transfer) are judged on the envelope only. Otherwise tolerance as G9 (gate_ok on the fine mesh: normal terms < 1 % of own peak,
# shear terms < 1 % of own peak after removing the O((kR)^2) dynamic phase and < 1 % of the envelope).
include(joinpath(@__DIR__, "tust_compare.jl"))
include(joinpath(ROOT, "src", "lined_reference.jl"))

function fe_lined10(soil, liner, mode, hR; R=2.0, LR=500.0, Nl=4, mk_extra=(;), interface=:slip)
    kt = 2pi / (LR * R)
    w = omega_for_k(soil, kt; hydraulic=:sealed)
    inc = rayleigh(soil, w; ux0=P.tust_ux0(mode, 0.3)[1], hydraulic=:sealed)
    k = real(inc.k)
    mk = merge(limit_mesh(hR=hR), (tl=0.05R, Nl=Nl), mk_extra)
    pml = design_pml(x0=mk.Lx, y0=-mk.Ly, L=mk.Lpml, k=k, xref=mk.Lx)
    res = P.run_tunnel(soil=soil, liner=liner, omega=w, inc=inc, meshkw=mk, pml=pml, hyd_surface=:sealed, hyd_wall=:sealed,
                       verbose=false, interface=interface)
    lf = res.liner; G = soil.G
    th_w = mod.(res.wall.theta, 2pi); ord = sortperm(th_w)
    # liner outer (contact) tangential slip and normal gap on the interface nodes
    gap = 0.0; slipmax = 0.0; umax = 0.0
    if interface === :slip
        yc = res.mesh.info[:yc]
        for (kl, ks) in zip(res.mesh.sets[:liner_outer], res.mesh.sets[:wall])
            th = atan(res.mesh.X[2, ks] - yc, res.mesh.X[1, ks])
            ul = [res.x[res.dm.U[1, kl]], res.x[res.dm.U[2, kl]]]; us = [res.x[res.dm.U[1, ks]], res.x[res.dm.U[2, ks]]]
            gap = max(gap, abs(dot([cos(th), sin(th)], ul .- us)))
            slipmax = max(slipmax, abs(dot([-sin(th), cos(th)], ul .- us))); umax = max(umax, norm(us))
        end
    end
    (; theta=lf.theta, N=lf.N ./ (k * G * R), M=lf.M ./ (k * G * R^2), p=res.wall.p[ord] ./ (k * G),
       stt=res.wall.stt[ord] ./ (k * G), srt=res.wall.srt[ord] ./ (k * G), thw=th_w[ord], k, ndof=res.ndof,
       gap_rel=gap / umax, slip_rel=slipmax / umax)
end

# Errors reported for each quantity: the normal-family error and the unrotated shear-family errors (own peak and
# envelope), all at fixed phase, and the phase-adjusted shear-family own-peak error "shear_err_own_phase_removed",
# after a fitted global phase "phase_eps" (least-squares rotation of the FE curve onto the reference shear family;
# the lag is O((kR)^2), Table 5 of the paper). All are stored; the fine-mesh criterion uses the normal own-peak
# error, the unrotated shear envelope error and the phase-adjusted shear own-peak error.
function metrics10(fe, refN, refS, mode)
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
fourier_interp(v, th) = (Mv = length(v); ns = -Mv÷2+1:Mv÷2;
    c_ = Dict(n => sum(v[j] * cis(-n * 2pi * (j - 1) / Mv) for j in 1:Mv) / Mv for n in ns);
    [real(sum(c_[n] * cis(n * t) for n in ns)) for t in th])

g10 = Dict{String,Any}()
@testset "G10 full-slip liner interface" begin
    R = 2.0; kro = 2pi / 500
    S = TUST_SOIL
    liner = Elastic(E=26e9, nu=0.2, rho=2500.0)
    Er = liner.G * 2 * (1 + liner.nu) / S.G
    @testset "reference checks" begin
        th = [2pi * (j - 1) / 128 for j in 1:128]
        for mode in (:drained, :undrained)
            weak = lined_reference(mode, 0.3, 2.0, kro, :normal; E_ratio=1e-9, nu_l=0.2, toR=0.05, Lm=20, M=128, interface=:slip)
            un = tust_wall(mode, 0.3, 2.0, kro, th)[:normal]
            dw = maximum(abs.(weak.stt .- un.stt)) / maximum(abs.(un.stt))
            sl = lined_reference(mode, 0.3, 2.0, kro, :normal; E_ratio=Er, nu_l=0.2, toR=0.05, Lm=20, M=128, interface=:slip)
            bo = lined_reference(mode, 0.3, 2.0, kro, :normal; E_ratio=Er, nu_l=0.2, toR=0.05, Lm=20, M=128, interface=:bonded)
            srt_rel = maximum(abs.(sl.srt)) / maximum(abs.(sl.srr))
            dM = maximum(abs.(sl.M .- bo.M)) / maximum(abs.(bo.M)); dN = maximum(abs.(sl.N .- bo.N)) / maximum(abs.(bo.N))
            g10["ref_$(mode)"] = Dict("weak_liner_vs_unlined_stt" => dw, "slip_wall_shear_over_normal" => srt_rel,
                                      "slip_vs_bonded_M_rel" => dM, "slip_vs_bonded_N_rel" => dN)
            @printf("  reference %-9s: weak-liner limit vs unlined C %.1e; slip wall shear/normal traction %.1e; slip vs bonded: N %.3f, M %.3f\n",
                mode, dw, srt_rel, dN, dM)
            @test dw < 1e-6 && srt_rel < 1e-6
        end
    end
    for (mode, soil) in ((:drained, Elastic(G=S.G, nu=S.nu, rho=S.rho)),
                         (:undrained, Biot(G=S.G, nu=S.nu, n=S.n, rho_s=tust_rho_s(), rho_f=S.rho_f, alpha=1.0, invM=0.0, kD=1e-12)))
        for hR in (2.0, 10.0)
            refs = Dict(br => lined_reference(mode, 0.3, hR, kro, br; E_ratio=Er, nu_l=0.2, toR=0.05, Lm=20, M=128, interface=:slip)
                        for br in (:normal, :shear))
            for (mname, extra) in (("base", (Nth=128,)), ("fine", (Nth=192, dr_wall=R / 400)))
                fe = fe_lined10(soil, liner, mode, hR; mk_extra=extra)
                rec = Dict{String,Any}("dofs" => fe.ndof, "interface_gap_rel" => fe.gap_rel, "interface_slip_rel" => fe.slip_rel)
                for (q, fev) in (("N", fe.N), ("M", fe.M))
                    rec[q] = metrics10(fev, fourier_interp(getfield(refs[:normal], Symbol(q)), fe.theta),
                                       fourier_interp(getfield(refs[:shear], Symbol(q)), fe.theta), mode)
                end
                rec["stt_wall"] = metrics10(fe.stt, fourier_interp(refs[:normal].stt, fe.thw), fourier_interp(refs[:shear].stt, fe.thw), mode)
                mode === :undrained && (rec["p_wall"] = metrics10(fe.p, fourier_interp(refs[:normal].p, fe.thw), fourier_interp(refs[:shear].p, fe.thw), mode))
                rec["fe_wall_shear_over_hoop"] = maximum(abs.(fe.srt)) / maximum(abs.(fe.stt))
                g10["$(mode)_h$(Int(hR))_$(mname)"] = rec
                @printf("  %-9s h/R=%-2d %-4s gap %.1e slip %.2e  wall shear/hoop %.1e\n", mode, Int(hR), mname, fe.gap_rel, fe.slip_rel, rec["fe_wall_shear_over_hoop"])
                for q in sort([q for q in keys(rec) if rec[q] isa Dict])
                    d = rec[q]
                    @printf("     %-8s normal err/own %.2e | shear err/own %.2e (phase-removed %.2e) | err/envelope %.2e %.2e | peaks %.4g %.4g\n",
                        q, d["normal_err_own"], d["shear_err_own"], d["shear_err_own_phase_removed"], d["normal_err_envelope"],
                        d["shear_err_envelope"], d["peak_normal"], d["peak_shear"])
                    # a family whose peak is below 1 % of the envelope (full-slip shear-family thrust: ~4 (kR)^2 of the
                    # envelope) is below the O((kR)^2) resolution of a quasi-static reference: judged on the envelope only
                    env = sqrt(d["peak_normal"]^2 + d["peak_shear"]^2)
                    # Criterion: own_ok uses the phase-adjusted shear own-peak error shear_err_own_phase_removed (see metrics10).
                    own_ok = d["peak_shear"] < 0.01 * env ? true : d["shear_err_own_phase_removed"] < 0.01
                    rec["$(q)_shear_judged_on"] = d["peak_shear"] < 0.01 * env ? "envelope (family below 1 % of envelope)" : "own peak (phase removed)"
                    mname == "fine" && @test d["normal_err_own"] < 0.01 && d["shear_err_envelope"] < 0.01 && own_ok
                end
                @test fe.gap_rel < 1e-12
            end
        end
    end
end
save_result("g10_slip", g10)
