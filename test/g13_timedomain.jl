# G13 Time-domain mode (A4): HHT-alpha integration of the same K, C, M (Abaqus form, beta = (1-a)^2/4,
# gamma = 1/2 - a), quintic-ramped harmonic DRM loading, Fourier extraction over the last cycles.
# Case: equal-order UWQ8 (Abaqus discretization), production soil, sealed, h/R = 2, lambda/R = 100, unlined,
# graded absorbing layer of the A5 design (L = lambda, a0max = 3 w, m = 2) with a fixed outer edge.
# Checks: (a) the integrator reproduces the exact steady state of the time-discrete recurrence (same dt) once the
# transient has decayed -> settling history vs number of cycles; (b) time-discrete steady state vs the frequency-
# domain solution: amplitude/phase error vs dt, O((w dt)^2); (c) HHT a = -0.05; (d) time-consistent DRM forces
# (discrete operator in F0) remove the dispersion of the incident field.
# Normalization: induced field at the wall (stt, p, Delta d). Tolerances: (a) 1e-4 of the induced field after the
# settling time (well below the 1 % target, it only has to certify the transient has gone); (b) second-order
# convergence (observed rate 2 +- 0.2) and < 1 % at w dt = 2 pi/40.
include(joinpath(@__DIR__, "common.jl"))
include(joinpath(ROOT, "scripts", "absorbing_study.jl"))

function td_setup(; Nth=16)
    cs = case_setup(soilkind=:production, LR=100.0)
    lam = cs.lam
    mk = (R=cs.R, h=cs.h, Nth=Nth, hmax=10.0, a=4cs.R, d=cs.h + 4cs.R, Lx=40.0, Ly=cs.h + 40.0, Lpml=lam, Npml=12, dr_wall=cs.R / 50, tl=0.0, Nl=2)
    setup = P.absorbing_setup(a0max=3cs.w, a1max=0.0, m=2)
    pre = P.run_tunnel(soil=UWQ8(cs.soilb), omega=cs.w, inc=cs.inc, meshkw=mk, pml=nothing, q8=true, verbose=false,
                       setup! =setup, solve=false)
    K, C, M = P.assemble_KCM(pre.mesh, pre.dm, pre.mats; ps=pre.ps)
    # dofs needed for the wall fields: all dofs of soil elements touching the wall
    wl = Set(pre.mesh.sets[:wall]); rec = Int[]
    for e in axes(pre.mesh.E, 2)
        any(k in wl for k in pre.mesh.E[:, e]) || continue
        append!(rec, P.elemdofs(pre.dm, pre.mesh.E[:, e], pre.mats[pre.mesh.mat[e]]))
    end
    (; cs, pre, K, C, M, rec=unique(rec))
end

function steady(K, C, M, T, F, omega; kw...)
    S, fl = P.steady_matrix(K, C, M, omega; kw...)
    Tt = sparse(transpose(T))
    T * (lu(Tt * S * T) \ (Tt * (fl .* F)))
end

function wallq(S, x)
    res = (mesh=S.pre.mesh, wall=P.wall_fields(S.pre.mesh, S.pre.dm, S.pre.mats, x; ps=S.pre.ps), liner=nothing)
    wall_metrics(res, S.cs.inc)
end
werr(a, b, ref) = (stt=relerr(a.stt, b.stt, ref.stt_ind), p=relerr(a.p, b.p, ref.p_ind), dd=relerr(a.dd, b.dd, ref.dd_ind))
wmax(e) = max(e.stt, e.p, e.dd)

g13 = Dict{String,Any}()
@testset "G13 time domain (HHT) vs frequency domain" begin
    S = td_setup()
    cs = S.cs; w = cs.w; Tp = 2pi / w
    F0, F1, F2, _ = P.drm_force_td(S.pre.mesh, S.pre.dm, S.pre.mats, w, cs.inc; ps=S.pre.ps)
    @test norm(F0 .- S.pre.f) / norm(S.pre.f) < 1e-12           # same DRM force as the frequency-domain path
    xfd = steady(S.K, S.C, S.M, S.pre.T, F0, w)
    qfd = wallq(S, xfd)
    g13["ndof"] = size(S.pre.T, 2); g13["f_Hz"] = w / 2pi
    @printf("  case: %d reduced dofs, f = %.4f Hz, induced peaks: stt %.3g Pa, p %.3g Pa\n", size(S.pre.T, 2), w / 2pi,
        maximum(abs.(qfd.stt_ind)), maximum(abs.(qfd.p_ind)))
    rows = []
    for (alpha, nper) in ((0.0, 20), (0.0, 40), (0.0, 80), (-0.05, 40))
        dt = Tp / nper
        xd = steady(S.K, S.C, S.M, S.pre.T, F0, w; dt=dt, alpha=alpha)
        qd = wallq(S, xd)
        e_disc = werr(qd, qfd, qfd)
        # time-consistent DRM: discrete operator in the incident-force term
        dmu = P.discrete_multipliers(w, dt; alpha=alpha)
        F0c, _, _, _ = P.drm_force_td(S.pre.mesh, S.pre.dm, S.pre.mats, w, cs.inc; ps=S.pre.ps, steady=(sv=dmu.sv, sa=dmu.sa))
        qc = wallq(S, steady(S.K, S.C, S.M, S.pre.T, F0c, w; dt=dt, alpha=alpha))
        e_cons = werr(qc, qfd, qfd)
        # transient run: ramp 2 T, total 14 T, extract the last 2 cycles; settling history
        ncyc = 14
        times, H = P.integrate_hht(S.K, S.C, S.M, S.pre.T, F0, F1, F2; omega=w, dt=dt, nsteps=ncyc * nper, Tr=2Tp,
                                   alpha=alpha, record=S.rec)
        hist = Dict{Int,Float64}()
        for c_end in (4, 6, 8, 10, 12, 14)
            idx = 1:(c_end*nper+1)
            z = P.harmonic_extract(times[idx], H[idx, :], w; ncyc=2, nper=nper)
            xt = zeros(ComplexF64, length(xd)); xt[S.rec] .= z
            hist[c_end] = wmax(werr(wallq(S, xt), qd, qfd))
        end
        row = Dict("alpha" => alpha, "dt_over_T" => 1 / nper, "w_dt" => w * dt, "disc_vs_fd" => e_disc,
                   "consistent_drm_disc_vs_fd" => e_cons, "td_vs_disc_by_cycle" => hist)
        push!(rows, row)
        @printf("  a=%5.2f dt=T/%-3d: discrete-steady vs FD: stt %.2e p %.2e dd %.2e | time-consistent DRM: %.2e | TD vs discrete steady after %s cycles: %s\n",
            alpha, nper, e_disc.stt, e_disc.p, e_disc.dd, wmax(e_cons), join(sort(collect(keys(hist))), "/"),
            join([@sprintf("%.1e", hist[c]) for c in sort(collect(keys(hist)))], " "))
    end
    g13["runs"] = rows
    e20 = wmax(rows[1]["disc_vs_fd"]); e40 = wmax(rows[2]["disc_vs_fd"]); e80 = wmax(rows[3]["disc_vs_fd"])
    rate = log2(e40 / e80)
    g13["dt_convergence_rate"] = rate
    @printf("  discrete vs FD convergence: %.2e -> %.2e -> %.2e, observed rate %.2f\n", e20, e40, e80, rate)
    @test abs(rate - 2) < 0.2 && e40 < 0.01
    for r in rows
        @test r["td_vs_disc_by_cycle"][14] < 1e-4
    end
    # settling time: first cycle count at which TD agrees with the discrete steady state to 1e-3 of the induced field
    st = minimum(c for c in sort(collect(keys(rows[2]["td_vs_disc_by_cycle"]))) if rows[2]["td_vs_disc_by_cycle"][c] < 1e-3)
    g13["settling_cycles_1e-3"] = st
    @printf("  settling (TD within 1e-3 of the induced field, dt = T/40): %d cycles (ramp 2 T + extraction 2 T included)\n", st)
end
save_result("g13_timedomain", g13)
