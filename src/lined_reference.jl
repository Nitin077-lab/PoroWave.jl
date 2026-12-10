# Quasi-static lined-opening reference: TUSTRevised solution-C ground (complete loading, single-valued basis)
# coupled to the plane-strain elastic annulus R-t..R (free inner surface, bonded outer surface).
# Annulus modal stiffness: Julia port of the authors' Python annulus reference (state y = [u_r, u_t, r s_rr/E,
# r s_rt/E] in s = log r, dy/ds = A_n y; outer traction = (E/R) K_n [u_r; u_t]).
# Coupling (per family, real fields packed as complex Cartesian u_x + i u_y):
#   d = FC[-s^I e_r] + FC[t_liner(u^I + u^c(d))],   u^c(d) real-linear (TUSTRevised.solve_branch with dl = d).
# Units: stresses / (A k G), displacements / A, coordinates / R (TUST normalization). Liner inertia neglected.
include(joinpath(@__DIR__, "tust_reference.jl"))
using LinearAlgebra

function annulus_generator(n::Int, nu)
    g = 1 / (2(1 + nu)); lam = nu / ((1 + nu) * (1 - 2nu)); L = lam + 2g
    a = ComplexF64[-lam/L, -im*n*lam/L, 1/L, 0]
    b = ComplexF64[-im*n, 1, 0, 1/g]
    hoop = lam .* a .+ L .* ComplexF64[1, im*n, 0, 0]
    A = permutedims(hcat(a, b, hoop .+ ComplexF64[0, 0, 0, -im*n], -im * n .* hoop .+ ComplexF64[0, 0, 0, -1]))
    A, hoop
end
function annulus_K(n, nu, toR)
    A, _ = annulus_generator(n, nu)
    T = exp(A * (-log1p(-toR)))
    T[3:4, 1:2] / T[1:2, 1:2]
end

"Liner outer traction (s_rr, s_rt) [same units as E] from outer displacement fields w, v (real, uniform grid)."
function liner_traction(w, v, E, nu, toR, R)
    M = length(w)
    W = [sum(w[j] * cis(-n * 2pi * (j - 1) / M) for j in 1:M) / M for n in -M÷2+1:M÷2]
    V = [sum(v[j] * cis(-n * 2pi * (j - 1) / M) for j in 1:M) / M for n in -M÷2+1:M÷2]
    ns = collect(-M÷2+1:M÷2)
    Q = [(E / R) * (annulus_K(n, nu, toR) * [W[i], V[i]]) for (i, n) in enumerate(ns)]
    qr = [real(sum(Q[i][1] * cis(ns[i] * 2pi * (j - 1) / M) for i in eachindex(ns))) for j in 1:M]
    qt = [real(sum(Q[i][2] * cis(ns[i] * 2pi * (j - 1) / M) for i in eachindex(ns))) for j in 1:M]
    qr, qt, ns, W, V, Q
end

"""
Full-slip liner (bilateral contact, zero shear traction, no opening): the annulus is loaded by the radial traction
only, so per mode n the outer state satisfies s_rt = 0: V = -K21/K22 W and s_rr = (E/R) k_n W with
k_n = K11 - K12 K21 / K22 (n = 0: K12 = K21 = K22 = 0, k = K11; n = +-1: k = 0, rigid translation).
Returns qr, qt (= 0), ns, W, V, Q like liner_traction.
"""
function liner_traction_slip(w, E, nu, toR, R)
    M = length(w)
    W = [sum(w[j] * cis(-n * 2pi * (j - 1) / M) for j in 1:M) / M for n in -M÷2+1:M÷2]
    ns = collect(-M÷2+1:M÷2)
    V = similar(W); Q = Vector{Vector{ComplexF64}}(undef, length(ns))
    for (i, n) in enumerate(ns)
        K = annulus_K(n, nu, toR)
        if abs(K[2, 2]) < 1e-10 * abs(K[1, 1])
            V[i] = 0; k = K[1, 1]
        else
            V[i] = -K[2, 1] / K[2, 2] * W[i]; k = K[1, 1] - K[1, 2] * K[2, 1] / K[2, 2]
        end
        Q[i] = ComplexF64[(E / R) * k * W[i], 0]
    end
    qr = [real(sum(Q[i][1] * cis(ns[i] * 2pi * (j - 1) / M) for i in eachindex(ns))) for j in 1:M]
    qr, zeros(M), ns, W, V, Q
end

"Thrust and moment (about the mid-surface) through the annulus thickness from the outer state."
function annulus_forces(ns, W, V, Q, E, nu, toR, R; ngp=16)
    xg, wg = PoroWave.gauss1d(ngp)
    t = toR * R; rs = R - t / 2 .+ t / 2 .* xg; ws = wg .* t / 2
    M = length(ns)
    Nn = zeros(ComplexF64, M); Mn = zeros(ComplexF64, M)
    for (i, n) in enumerate(ns)
        A, hoop = annulus_generator(n, nu)
        y0 = ComplexF64[W[i], V[i], R / E * Q[i][1], R / E * Q[i][2]]
        for (r, wgt) in zip(rs, ws)
            s = E / r * sum(hoop .* (exp(A * log(r / R)) * y0))
            Nn[i] += wgt * s; Mn[i] += wgt * s * (r - (R - t / 2))
        end
    end
    th = [2pi * (j - 1) / M for j in 1:M]
    N = [real(sum(Nn[i] * cis(ns[i] * t) for i in eachindex(ns))) for t in th]
    Mo = [real(sum(Mn[i] * cis(ns[i] * t) for i in eachindex(ns))) for t in th]
    th, N, Mo
end

"""
    lined_reference(mode, nu, hd, kro; E_ratio, nu_l, toR, Lm=24, M=256)

Coupled quasi-static solution for one family (:normal / :shear). E_ratio = E_liner / G_ground.
Returns theta (uniform, from the right springline), thrust N / (A k G R), moment M / (A k G R^2), u_r of the
liner outer surface (A), and the wall pore pressure (undrained) in A k G.
"""
lined_reference(mode::Symbol, nu, hd, kro, br::Symbol; E_ratio, nu_l, toR, Lm=24, M=256, interface=:bonded) =
    tust_cached(lined_reference_live, :lined_reference, mode, nu, hd, kro, br; E_ratio, nu_l, toR, Lm, M, interface)
function lined_reference_live(mode::Symbol, nu, hd, kro, br::Symbol; E_ratio, nu_l, toR, Lm=24, M=256, interface=:bonded)
    interface in (:bonded, :slip) || throw(ArgumentError("interface must be :bonded or :slip"))
    iseven(M) || throw(ArgumentError("M must be even"))
    TR = tust_program()
    c = TR.Case(mode, nu, hd, kro)
    th = [2pi * (j - 1) / M for j in 1:M]
    z = [complex(cos(t), -hd + sin(t)) for t in th]
    # incident family field on the wall (complete loading/recombination, as TUSTRevised.wall_fields)
    finc = [TR.incident_at(c, real(zz), imag(zz), br, :complete) for zz in z]
    uI = [complex(f.ux, f.uy) for f in finc]
    tinc = [-((f.sxx * cos(t) + f.sxy * sin(t)) + im * (f.sxy * cos(t) + f.syy * sin(t))) for (f, t) in zip(finc, th)]
    FC(v) = Dict(l => sum(v[j] * cis(-l * th[j]) for j in 1:M) / M for l in -Lm:Lm)
    # liner: dimensionless E/(G) with displacements in A, lengths in R: traction / (AkG) = E_ratio/(kro) * K u/A
    function tl(u)   # u: complex Cartesian displacement on the wall (units A)
        w = [real(u[j] * cis(-th[j])) for j in 1:M]; v = [imag(u[j] * cis(-th[j])) for j in 1:M]
        qr, qt, _ = interface === :slip ? liner_traction_slip(w, E_ratio / kro, nu_l, toR, 1.0) :
                    liner_traction(w, v, E_ratio / kro, nu_l, toR, 1.0)
        [(qr[j] + im * qt[j]) * cis(th[j]) for j in 1:M]
    end
    ucorr(d) = (s = TR.solve_branch(c, br; dl=d); [TR.correction(s, zz).U for zz in z])
    ls = collect(-Lm:Lm); nb = 2length(ls)
    d0 = FC(tinc)
    rhs_c = FC(tl(uI)); b = zeros(nb); Amat = zeros(nb, nb)
    for (i, l) in enumerate(ls)
        v = d0[l] + rhs_c[l]; b[2i-1] = real(v); b[2i] = imag(v)
    end
    for (jcol, l) in enumerate(ls), (part, val) in ((1, 1.0 + 0im), (2, 0.0 + 1im))
        uc = ucorr(Dict(l => val))
        Fc = FC(tl(uc))
        col = 2jcol - 2 + part
        for (i, ll) in enumerate(ls)
            e = (ll == l ? val : 0.0im) - Fc[ll]
            Amat[2i-1, col] = real(e); Amat[2i, col] = imag(e)
        end
    end
    xs = Amat \ b
    d = Dict(l => complex(xs[2i-1], xs[2i]) for (i, l) in enumerate(ls))
    s = TR.solve_branch(c, br; dl=d)
    corr = [TR.correction(s, zz) for zz in z]
    utot = uI .+ [cr.U for cr in corr]
    w = [real(utot[j] * cis(-th[j])) for j in 1:M]; v = [imag(utot[j] * cis(-th[j])) for j in 1:M]
    qr, qt, ns, W, V, Q = interface === :slip ? liner_traction_slip(w, E_ratio / kro, nu_l, toR, 1.0) :
                          liner_traction(w, v, E_ratio / kro, nu_l, toR, 1.0)
    thf, N, Mo = annulus_forces(ns, W, V, Q, E_ratio / kro, nu_l, toR, 1.0)
    p = mode === :undrained ? [f.p - (cr.sxx + cr.syy) / 2 for (f, cr) in zip(finc, corr)] : zeros(M)
    # soil-side wall hoop stress (total) and the radial/shear contact tractions
    stt = similar(th); srt = similar(th); srr = similar(th)
    for (j, t) in enumerate(th)
        f = finc[j]; cr = corr[j]
        sxx = f.sxx + cr.sxx; syy = f.syy + cr.syy; sxy = f.sxy + cr.sxy
        co, si = cos(t), sin(t)
        stt[j] = sxx * si^2 + syy * co^2 - 2sxy * si * co
        srr[j] = sxx * co^2 + syy * si^2 + 2sxy * si * co
        srt[j] = (syy - sxx) * si * co + sxy * (co^2 - si^2)
    end
    # liner stresses here are in units A k G (E_ratio/kro with u in A and r in R): N in A k G R, M in A k G R^2
    (; theta=th, N, M=Mo, ur=w, p, d, cond=cond(Amat), stt, stt_eff=stt .+ p, srr, srt)
end
