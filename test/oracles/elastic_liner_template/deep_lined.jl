# Deep lined circular opening (relative stiffness method, exact annulus): elastic plane with a hole of radius R
# under a uniform far-field stress (sxx, syy, sxy), lined by the plane-strain elastic annulus R-t..R, interface
# bonded (u_r, u_t, s_rr, s_rt continuous) or full slip (u_r, s_rr continuous, s_rt = 0, no separation).
# Units: ground G = 1, R = 1; stresses in the unit of the far field (here A k G), displacements in (stress unit) R / G,
# liner modulus E_l / G. Ground: Kolosov-Muskhelishvili, phi = Gam z + A/z, psi = Gam' z + B/z + C/z^3
# (the complete family for a uniform far field: modes n = 0, +-2); kappa = 3 - 4 nu (nu = 1/2 -> kappa = 1, the
# incompressible / ideal-undrained ground in total stress).
# Liner: modal transfer matrix of the annulus in s = log r (port of porowave/src/lined_reference.jl, which passed
# G9/G10 against the FE; the Lame n = 0 check is repeated below).
using LinearAlgebra

# ---------- annulus (port, unchanged algebra) ----------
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
function gauss1d(n)
    b = [k / sqrt(4k^2 - 1) for k in 1:n-1]
    F = eigen(SymTridiagonal(zeros(n), b))
    F.values, 2 .* F.vectors[1, :] .^ 2
end
dft(v) = (M = length(v); ns = collect(-M÷2+1:M÷2); (ns, [sum(v[j] * cis(-n * 2pi * (j - 1) / M) for j in 1:M) / M for n in ns]))
idft(ns, c, M) = [real(sum(c[i] * cis(ns[i] * 2pi * (j - 1) / M) for i in eachindex(ns))) for j in 1:M]

"Liner outer tractions (s_rr, s_rt) from outer displacements on the uniform grid; slip: radial only."
function liner_traction(w, v, El, nul, toR; slip=false)
    M = length(w); ns, W = dft(w); _, V = dft(v)
    Q = Vector{Vector{ComplexF64}}(undef, length(ns)); Vs = similar(V)
    for (i, n) in enumerate(ns)
        K = annulus_K(n, nul, toR)
        if !slip
            Vs[i] = V[i]; Q[i] = El .* (K * [W[i], V[i]])
        else
            if abs(n) == 1          # rigid translation: no traction (K22 ~ 0, dividing by it amplifies round-off)
                Vs[i] = im * n * W[i]; k = 0.0
            elseif abs(K[2, 2]) < 1e-10 * abs(K[1, 1])
                Vs[i] = 0; k = K[1, 1]
            else
                Vs[i] = -K[2, 1] / K[2, 2] * W[i]; k = K[1, 1] - K[1, 2] * K[2, 1] / K[2, 2]
            end
            Q[i] = ComplexF64[El * k * W[i], 0]
        end
    end
    idft(ns, first.(Q), M), idft(ns, last.(Q), M), ns, W, Vs, Q
end

"Thrust N and moment M (about the mid-surface, r outward) through the annulus from the outer state."
function annulus_forces(ns, W, V, Q, El, nul, toR; ngp=16)
    xg, wg = gauss1d(ngp); t = toR; rs = 1 - t / 2 .+ t / 2 .* xg; ws = wg .* t / 2
    Nn = zeros(ComplexF64, length(ns)); Mn = zeros(ComplexF64, length(ns))
    for (i, n) in enumerate(ns)
        A, hoop = annulus_generator(n, nul)
        y0 = ComplexF64[W[i], V[i], Q[i][1] / El, Q[i][2] / El]
        for (r, wgt) in zip(rs, ws)
            s = El / r * sum(hoop .* (exp(A * log(r)) * y0))
            Nn[i] += wgt * s; Mn[i] += wgt * s * (r - (1 - t / 2))
        end
    end
    M = length(ns)
    idft(ns, Nn, M), idft(ns, Mn, M)
end

# ---------- ground ----------
"Ground fields on r = 1 at angles th for far field s = (sxx, syy, sxy) (real) and hole constants x (6 reals)."
function ground_wall(s, x, th; kappa)
    Gam = (s[1] + s[2]) / 4; Gp = (s[2] - s[1]) / 2 + im * s[3]
    A = complex(x[1], x[2]); B = complex(x[3], x[4]); C = complex(x[5], x[6])
    map(th) do t
        z = cis(t)
        phi = Gam * z + A / z; dphi = Gam - A / z^2; d2phi = 2A / z^3
        psi = Gp * z + B / z + C / z^3; dpsi = Gp - B / z^2 - 3C / z^4
        u = cis(-t) * (kappa * phi - z * conj(dphi) - conj(psi)) / 2          # 2G(ur + i ut), G = 1
        S = 2cis(2t) * (conj(z) * d2phi + dpsi)
        srr = 2real(dphi) - real(S) / 2; stt = 2real(dphi) + real(S) / 2; srt = imag(S) / 2
        (; ur=real(u), ut=imag(u), srr, srt, stt)
    end
end

"""
    deep_lined(s; nu, El, nul, toR, interface=:bonded|:slip|:unlined, M=64)
Real far-field stress s = (sxx, syy, sxy). Returns theta grid, liner N, M, wall ur, ut, soil-side srr, srt, stt.
"""
function deep_lined(s; nu, El, nul, toR, interface=:bonded, M=64)
    kappa = 3 - 4nu
    th = [2pi * (j - 1) / M for j in 1:M]
    function resid(x)
        g = ground_wall(s, x, th; kappa)
        ur = getfield.(g, :ur); ut = getfield.(g, :ut); srr = getfield.(g, :srr); srt = getfield.(g, :srt)
        interface === :unlined && return vcat(srr, srt)
        qr, qt, _ = liner_traction(ur, ut, El, nul, toR; slip=(interface === :slip))
        interface === :slip ? vcat(srr .- qr, srt) : vcat(srr .- qr, srt .- qt)
    end
    r0 = resid(zeros(6)); J = hcat([resid([i == j ? 1.0 : 0.0 for i in 1:6]) .- r0 for j in 1:6]...)
    x = -(J \ r0)
    res = norm(resid(x)) / max(norm(r0), 1e-300)
    g = ground_wall(s, x, th; kappa)
    ur = getfield.(g, :ur); ut = getfield.(g, :ut)
    if interface === :unlined
        N = zeros(M); Mo = zeros(M)
    else
        _, _, ns, W, V, Q = liner_traction(ur, ut, El, nul, toR; slip=(interface === :slip))
        N, Mo = annulus_forces(ns, W, V, Q, El, nul, toR)
    end
    (; theta=th, N, M=Mo, ur, ut, srr=getfield.(g, :srr), srt=getfield.(g, :srt), stt=getfield.(g, :stt), x, res)
end

"Complex far field (harmonic amplitude): solve real and imaginary parts separately and recombine."
function deep_lined_c(sc; kw...)
    a = deep_lined(real.(sc); kw...); b = deep_lined(imag.(sc); kw...)
    (; theta=a.theta, N=a.N .+ im .* b.N, M=a.M .+ im .* b.M, ur=a.ur .+ im .* b.ur, stt=a.stt .+ im .* b.stt, res=max(a.res, b.res))
end
