# Independent probes of the solver beyond the gates (11 Oct 2026):
#  P1 mode solver vs strong form, vs a generic generalized eigenproblem, vs Biot's low- and high-frequency limits
#  P2 Rayleigh root robustness over k_D (1e-12..1 m/s), frequency (0.1..100 Hz), sealed/drained, with limit checks
#  P3 manufactured solution at omega/omega_c = 2e-5 and 2e3 (G2 ran only at 0.22)
#  P4 FE solve residual and one step of iterative refinement at extreme drag (k_D = 1e-12) and production soil
# Run: julia --project=. scripts/probe_strength.jl   -> results/probe_strength.json
using PoroWave, LinearAlgebra, SparseArrays, Printf, JSON3
const P = PoroWave
const ROOT = normpath(joinpath(@__DIR__, ".."))
out = Dict{String,Any}()
fails = String[]
check(cond, msg) = (cond || push!(fails, msg); cond)

# ------------------------------------------------------------------ P1 modes
println("P1 mode solver")
function strong_residual(m::Biot, w, kap, r, sg)
    d = P.lame(m) + 2m.G
    A = P.biot_Amat(m, w)
    a = [m.alpha - m.n, m.n]; v = [1.0, r]
    r1 = A * v .- [kap * d, 0.0] .- a .* sg                          # (A - kappa D) v - a sig = 0
    r2 = P.pressure_free(m) ? 0.0 : m.invM * sg - kap * (a[1] + a[2] * r)   # invM sig = kappa a'v
    # normalize by the size of the terms (for 1/M = 0 the constraint is a'v = 0, so |kappa a'v| itself is the residual)
    max(maximum(abs.(r1)) / (abs(w^2 * P.ms(m)) + abs(kap * d)), abs(r2) / max(abs(m.invM * sg), abs(kap) * (abs(a[1]) + abs(a[2] * r)), 1e-300))
end
"Generic 3x3 generalized eigenproblem for the same pencil: [A, -a; 0, invM] z = kappa [D, 0; a', 0] z, z = (v, sig)."
function generic_pmodes(m::Biot, w)
    d = P.lame(m) + 2m.G
    A = P.biot_Amat(m, w)
    a = [m.alpha - m.n, m.n]
    L = [A -a; 0 0 m.invM]; Rm = [d 0 0; 0 0 0; a[1] a[2] 0]
    ev = eigen(L, Rm).values
    sort(filter(isfinite, ev), by=abs)
end
p1 = Dict{String,Any}()
prod = production_material()
for (name, m, w) in (("production_1Hz", prod, 2pi), ("production_kD1e-12", Biot(G=1e8, nu=0.3, n=0.35, rho_s=2650.0, rho_f=1000.0, alpha=1.0, invM=0.0, kD=1e-12), 2pi * 0.33),
                     ("production_kD1_100Hz", production_material(kD=1.0), 2pi * 100), ("production_tau2", production_material(tau=2.0), 2pi),
                     ("production_tau2_kD1e-2_30Hz", production_material(kD=1e-2, tau=2.0), 2pi * 30), ("ideal_undrained", Biot(G=1e8, nu=0.3, n=0.35, rho_s=2650.0, rho_f=1000.0, alpha=1.0, invM=0.0, kD=1e-6), 2pi))
    modes = P.biot_pmodes(m, w)
    res = [strong_residual(m, w, kap, r, sg) for (kap, r, sg) in modes]
    gen = generic_pmodes(m, w)
    dgen = m.invM == 0 ? NaN : maximum(abs(modes[i][1] - gen[i]) / abs(gen[i]) for i in 1:2)   # invM = 0: generic pencil singular
    ks2, rs = P.biot_smode(m, w)
    Am = P.biot_Amat(m, w); rsres = abs(Am[2, 1] + Am[2, 2] * rs) / abs(Am[2, 2])      # fluid row of the S mode
    rg = regime(m, w, 2.0, 200.0)
    # low-frequency limits: fast P with Gassmann P-modulus, slow P diffusive kappa = i w / c_h
    Pu = P.lame(m) + 2m.G + (m.invM == 0 ? Inf : m.alpha^2 / m.invM)
    kfast_lim = isinf(Pu) ? 0.0 : P.density(m) * w^2 / Pu
    kslow_lim = rg.c_h > 0 ? im * w / rg.c_h : NaN
    fast = modes[1][1]; slow = modes[2][1]
    d_fast = isinf(Pu) ? abs(fast) * 1e3 : abs(fast - kfast_lim) / abs(kfast_lim)
    d_slow = isnan(kslow_lim) ? NaN : abs(slow - kslow_lim) / abs(kslow_lim)
    p1[name] = Dict("omega_over_omegac" => rg.omega_over_omegac, "strong_residual" => res, "generic_eigen_rel" => dgen, "smode_residual" => rsres,
                    "fast_vs_gassmann_rel" => d_fast, "slow_vs_diffusive_rel" => d_slow, "kappa_fast" => [real(fast), imag(fast)], "kappa_slow" => [real(slow), imag(slow)])
    @printf("  %-22s w/wc %.1e  strong resid %.1e %.1e  generic eig %.1e  S resid %.1e | fast vs Gassmann %.1e  slow vs i w/c_h %.1e\n",
            name, rg.omega_over_omegac, res[1], res[2], dgen, rsres, d_fast, d_slow)
    check(maximum(res) < 1e-10, "P1 $name strong residual"); check(rsres < 1e-12, "P1 $name S residual")
    isnan(dgen) || check(dgen < 1e-6, "P1 $name generic eigen")   # the generic 3x3 eigensolver loses digits on a pencil spanning 1e15; the closed form is the accurate one
    if rg.omega_over_omegac < 1e-4
        check(d_fast < 10rg.omega_over_omegac + 1e-9, "P1 $name fast limit"); isnan(d_slow) || check(d_slow < 10rg.omega_over_omegac + 1e-6, "P1 $name slow limit")
    end
end
# high-frequency (no drag) limit: undamped two-phase P velocities from the real symmetric pencil
let m = production_material(kD=1e3), w = 2pi * 10.0
    rg = regime(m, w, 2.0, 200.0); modes = P.biot_pmodes(m, w)
    d = P.lame(m) + 2m.G; M = P.biotM(m); a = [m.alpha - m.n, m.n]
    Kmat = [d+M*a[1]^2 M*a[1]*a[2]; M*a[1]*a[2] M*a[2]^2]; Mmat = Diagonal([P.ms(m), P.mf(m)])     # b = 0: K v = (w^2/kappa) M v
    ev = sort(eigen(Kmat, Matrix(Mmat)).values; rev=true); kap0 = w^2 ./ ev
    dd = maximum(abs(modes[i][1] - kap0[i]) / abs(kap0[i]) for i in 1:2)
    p1["no_drag_limit"] = Dict("omega_over_omegac" => rg.omega_over_omegac, "rel_diff_vs_undamped" => dd, "c_fast" => w / sqrt(real(kap0[1])), "c_slow" => w / sqrt(real(kap0[2])))
    @printf("  no-drag limit  w/wc %.1e: kappa vs undamped two-phase eigen %.1e (c_fast %.0f m/s, c_slow %.0f m/s)\n", rg.omega_over_omegac, dd, w / sqrt(real(kap0[1])), w / sqrt(real(kap0[2])))
    check(dd < 10 / rg.omega_over_omegac, "P1 no-drag limit")
end
out["P1_modes"] = p1

# ------------------------------------------------------------------ P2 Rayleigh scan
println("P2 Rayleigh root scan (production soil, G = 10 MPa)")
p2 = Dict{String,Any}(); rows = []
for kD in (1e-12, 1e-9, 1e-7, 1e-5, 1e-3, 1e-1, 1.0), f in (0.1, 1.0, 10.0, 100.0), hyd in (:sealed, :drained)
    m = production_material(kD=kD); w = 2pi * f
    rw = rayleigh(m, w; hydraulic=hyd)
    ks = sqrt(P.biot_smode(m, w)[1]); real(ks) < 0 && (ks = -ks)
    rg = regime(m, w, 2.0, 200.0)
    ok = rw.residual < 1e-9 && real(rw.k) > real(ks) && imag(rw.k) >= -1e-12 * abs(rw.k) && isfinite(rw.k)
    push!(rows, Dict("kD" => kD, "f" => f, "hydraulic" => string(hyd), "k" => [real(rw.k), imag(rw.k)], "k_over_ks" => real(rw.k) / real(ks),
                     "residual" => rw.residual, "omega_over_omegac" => rg.omega_over_omegac, "ok" => ok))
    ok || @printf("  ! kD %.0e f %g %s: residual %.1e k/ks %.4f Im k/|k| %.1e\n", kD, f, hyd, rw.residual, real(rw.k) / real(ks), imag(rw.k) / abs(rw.k))
    check(ok, "P2 kD=$kD f=$f $hyd")
end
p2["scan"] = rows
# limits: kD -> 0 sealed and drained -> elastic Rayleigh with nu_u (Gassmann)
let w = 2pi
    m0 = production_material(kD=1e-12); Pu = P.lame(m0) + 2m0.G + m0.alpha^2 / m0.invM; lu = Pu - 2m0.G; nuu = lu / (2(lu + m0.G))
    el = Elastic(G=m0.G, nu=nuu, rho=P.density(m0)); kel = rayleigh(el, w).k
    ks_ = rayleigh(m0, w; hydraulic=:sealed).k; kd_ = rayleigh(m0, w; hydraulic=:drained).k
    p2["limit_kD0"] = Dict("nu_u" => nuu, "k_elastic_nu_u" => real(kel), "k_sealed" => [real(ks_), imag(ks_)], "k_drained" => [real(kd_), imag(kd_)],
                           "rel_sealed" => abs(ks_ - kel) / abs(kel), "rel_drained" => abs(kd_ - kel) / abs(kel))
    @printf("  kD -> 0 (1e-12): sealed vs elastic nu_u %.1e, drained vs elastic nu_u %.1e (nu_u = %.5f)\n", abs(ks_ - kel) / abs(kel), abs(kd_ - kel) / abs(kel), nuu)
    # the remaining 5e-6 is the physical O(k delta) drainage-layer correction (delta = 6e-5 m at k_D = 1e-12, 1 Hz), see G6
    check(abs(ks_ - kel) / abs(kel) < 1e-4 && abs(kd_ - kel) / abs(kel) < 1e-4, "P2 kD->0 limit")
    # continuity in kD: monotone, smooth variation of Re k at 1 Hz (sealed), drained surface approaches sealed as kD -> 0
    kk = [rayleigh(production_material(kD=k), w; hydraulic=:drained).k for k in 10.0 .^ (-12:1:0)]
    p2["drained_k_vs_kD"] = [[real(k), imag(k)] for k in kk]
    # 2-D: the Rayleigh field must satisfy the surface conditions pointwise (independent of the determinant)
    for kDs in (1e-5, 1e-9, 1e-12)
        rw = rayleigh(production_material(kD=kDs), w; hydraulic=:drained)
        fld = P.field(rw, 0.3, 0.0)
        sc = Dict("syy_over_sxx" => abs(fld.st[2]) / abs(fld.st[1]), "sxy_over_sxx" => abs(fld.st[3]) / abs(fld.st[1]), "p_over_p_at_depth" => abs(fld.p) / abs(P.field(rw, 0.3, -0.5).p))
        p2["surface_check_drained_kD$(kDs)"] = sc
        @printf("  drained surface pointwise kD %.0e: syy/sxx %.1e  sxy/sxx %.1e  p(0)/p(-0.5 m) %.1e\n", kDs, sc["syy_over_sxx"], sc["sxy_over_sxx"], sc["p_over_p_at_depth"])
        check(sc["syy_over_sxx"] < 1e-9 && sc["sxy_over_sxx"] < 1e-9 && sc["p_over_p_at_depth"] < 1e-8, "P2 surface pointwise kD=$kDs")
    end
end
out["P2_rayleigh"] = p2

# ------------------------------------------------------------------ P3 MMS at extreme omega/omega_c
println("P3 manufactured solution at extreme omega/omega_c")
include(joinpath(ROOT, "test", "mms_defs.jl"))        # Trig, exact, forcing, mms_solve, mms_errors
p3 = Dict{String,Any}()
for (name, kD) in (("w_over_wc_2e-5", 0.045 * 1e-5), ("w_over_wc_0.22_G2", 0.045), ("w_over_wc_2e3", 0.045 * 1e4))
    m = Biot(G=1.0, nu=0.3, n=0.3, rho_s=2.0, rho_f=1.0, alpha=0.9993981481481482, invM=1 / 564.5579127937023, kD=kD, g=1.0)
    wc = m.n * m.g / m.kD
    errs = [mms_solve(m, n)[1] for n in (4, 8, 16)]
    rU = log2(errs[2].U / errs[3].U); rp = log2(errs[2].p / errs[3].p); rW = log2(errs[2].W / errs[3].W); rH = log2(errs[2].H1U / errs[3].H1U)
    p3[name] = Dict("omega_over_omegac" => 1.5 / wc, "U_L2" => [e.U for e in errs], "p_L2" => [e.p for e in errs], "W_L2" => [e.W for e in errs],
                    "rate_U" => rU, "rate_p" => rp, "rate_W" => rW, "rate_H1" => rH)
    @printf("  %-20s w/wc %.1e: U L2 %.2e -> %.2e (rate %.2f), p rate %.2f, W rate %.2f, H1 rate %.2f\n", name, 1.5 / wc, errs[2].U, errs[3].U, rU, rp, rW, rH)
    check(rU > 2.8 && rp > 1.85 && rH > 1.85 && rW > 1.4, "P3 $name rates")
end
out["P3_mms_extremes"] = p3

# ------------------------------------------------------------------ P4 residual and refinement at extreme drag
println("P4 FE residual / iterative refinement")
include(joinpath(ROOT, "test", "tust_compare.jl"))
p4 = Dict{String,Any}()
for (name, soil, mode) in (("undrained_kD1e-12", Biot(G=TUST_SOIL.G, nu=TUST_SOIL.nu, n=TUST_SOIL.n, rho_s=tust_rho_s(), rho_f=TUST_SOIL.rho_f, alpha=1.0, invM=0.0, kD=1e-12), :undrained),
                           ("undrained_kD1e-6", Biot(G=TUST_SOIL.G, nu=TUST_SOIL.nu, n=TUST_SOIL.n, rho_s=tust_rho_s(), rho_f=TUST_SOIL.rho_f, alpha=1.0, invM=0.0, kD=1e-6), :undrained),
                           ("production_lambda100", production_material(), :production))
    R = 2.0; LR = mode === :production ? 100.0 : 500.0; kt = 2pi / (LR * R)
    w = omega_for_k(soil, kt; hydraulic=:sealed)
    ux0 = mode === :undrained ? P.tust_ux0(:undrained, 0.3)[1] : 1e-3 + 0im
    inc = rayleigh(soil, w; ux0=ux0, hydraulic=:sealed); k = real(inc.k)
    mk = limit_mesh(hR=2.0)
    pml = design_pml(x0=mk.Lx, y0=-mk.Ly, L=mk.Lpml, k=k, xref=mk.Lx)
    res = P.run_tunnel(soil=soil, omega=w, inc=inc, meshkw=mk, pml=pml, verbose=false)
    A = P.assemble(res.mesh, res.dm, res.mats, w; pml=pml, ps=res.ps)
    T = res.T; g = res.g; f = res.f
    Tt = sparse(transpose(T)); Ar = Tt * A * T; b = Tt * (f .- A * g)
    F = lu(Ar); y = F \ b
    r0 = b .- Ar * y; comp0 = maximum(abs.(r0) ./ (abs.(Ar) * abs.(y) .+ abs.(b) .+ 1e-300))
    y = y .+ F \ r0                                  # the production path (solve_constrained, refine = 1)
    r1 = b .- Ar * y; rel1 = norm(r1) / norm(b)
    # row-scaled (componentwise) residual after the built-in refinement: |r_i| / (|Ar| |y| + |b|)_i
    comp = maximum(abs.(r1) ./ (abs.(Ar) * abs.(y) .+ abs.(b) .+ 1e-300))
    dy = F \ r1; y2 = y .+ dy                        # one EXTRA step: must change the wall fields only at the roundoff floor
    x1 = T * y .+ g; x2 = T * y2 .+ g
    w1 = P.wall_fields(res.mesh, res.dm, res.mats, x1; ps=res.ps); w2 = P.wall_fields(res.mesh, res.dm, res.mats, x2; ps=res.ps)
    dstt = maximum(abs.(w2.stt .- w1.stt)) / maximum(abs.(w1.stt)); dp = maximum(abs.(w1.p)) > 0 ? maximum(abs.(w2.p .- w1.p)) / maximum(abs.(w1.p)) : 0.0
    dur = maximum(abs.(w2.ur .- w1.ur)) / maximum(abs.(w1.ur))
    rg = regime(soil, w, R, LR * R)
    # magnitude spread of the matrix (conditioning indicator)
    amax = maximum(abs.(nonzeros(Ar))); amin = minimum(filter(>(0), abs.(nonzeros(Ar))))
    p4[name] = Dict("dofs" => size(Ar, 1), "omega_over_omegac" => rg.omega_over_omegac, "delta_over_R" => rg.delta_over_R, "rel_residual" => rel1, "componentwise_residual" => comp,
                    "componentwise_residual_before_refinement" => comp0,
                    "refinement_change_stt" => dstt, "refinement_change_p" => dp, "refinement_change_ur" => dur, "entry_magnitude_ratio" => amax / amin,
                    "wall_wr_minus_ur_over_ur" => maximum(abs.(w1.wr_minus_ur)) / maximum(abs.(w1.ur)))
    @printf("  %-22s dofs %d  w/wc %.1e  |A| spread %.1e  compwise resid LU %.1e -> refined %.1e | extra refinement step changes stt %.1e p %.1e ur %.1e | wall (W-U).n/u %.1e\n",
            name, size(Ar, 1), rg.omega_over_omegac, amax / amin, comp0, comp, dstt, dp, dur, p4[name]["wall_wr_minus_ur_over_ur"])
    # Same system factorised in relative unknowns w = W - U (plan of 10 Nov 2026, Phase 1; G72): residual, refinement
    # and componentwise residual are evaluated on the original reduced system Ar, exactly as above.
    Q = P.relative_transform(T, P.relative_pairs(res.dm)); Qt = sparse(transpose(Q))
    FQ = lu(sparse(Qt * Ar * Q)); qsolve(v) = Q * (FQ \ (Qt * v))
    yq = qsolve(b); yq = yq .+ qsolve(b .- Ar * yq)       # one refinement step, as the production path
    rq = b .- Ar * yq; compq = maximum(abs.(rq) ./ (abs.(Ar) * abs.(yq) .+ abs.(b) .+ 1e-300))
    wq = P.wall_fields(res.mesh, res.dm, res.mats, T * yq .+ g; ps=res.ps)
    dq = maximum(abs.(wq.stt .- w1.stt)) / maximum(abs.(w1.stt))
    p4[name]["componentwise_residual_relative_unknowns"] = compq; p4[name]["relative_vs_absolute_stt"] = dq
    @printf("    relative unknowns: compwise resid %.1e | wall stt vs absolute form %.1e\n", compq, dq)
    # the 2-norm residual is dominated by the drag rows (entries ~1e15 w); the componentwise residual and the change
    # from an extra refinement step (roundoff floor ~5e-8 at k_D = 1e-12, < 1e-10 otherwise) are the meaningful measures.
    # At k_D = 1e-12 the absolute-form residual is limited by the singular U-W drag block (Phase 1 finding; 1.2e-12 on
    # second reference computer, at the limit): there the 1e-12 limit applies to the relative form, and the absolute form must agree
    # with it and be stable under an extra refinement step. All other soils keep the absolute-form limit as well.
    absok = name == "undrained_kD1e-12" ? true : comp < 1e-12
    check(absok && compq < 1e-12 && dq < 1e-7 && dstt < 2e-7 && dur < 2e-7, "P4 $name residual/refinement")
end
out["P4_residual"] = p4
out["fails"] = fails
san(x::AbstractFloat) = isfinite(x) ? x : string(x)
san(x::AbstractDict) = Dict(string(k) => san(v) for (k, v) in x)
san(x::AbstractVector) = [san(v) for v in x]
san(x) = x
open(joinpath(get(ENV, "POROWAVE_RESULTS", joinpath(ROOT, "results")), "probe_strength.json"), "w") do io; JSON3.pretty(io, san(out)); end
println(isempty(fails) ? "ALL PROBES PASS" : "PROBE FAILURES: " * join(fails, "; "))
