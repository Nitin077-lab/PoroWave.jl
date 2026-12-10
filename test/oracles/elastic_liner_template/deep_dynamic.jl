# Deep estimate with the exact local load: lined circular opening (radius R, centre (0, -h)) in an elastic FULL space,
# loaded by the exact free field of the half-space (the Rayleigh wave, sampled on r = R), scattered field = outgoing
# waves in every Fourier mode n (Hankel H_n^(1), e^{-i w t} convention of PoroWave). The free surface is ignored for the
# scattered field only, so FE - this estimate isolates the free-surface interaction (depth); the one-term estimate
# (deep_lined.jl) additionally drops the field gradient over the opening (odd harmonics, O(kR)).
# Ground: elastic G, nu, rho (nu = 1/2: incompressible, the P potential becomes harmonic and lambda div -> -rho w^2 phi).
# Liner: exact annulus, quasi-static (massless; liner inertia is O((kR)^2)), bonded or full slip.
# Potentials per mode: phi = A f_n(r) e^{in th}, psi = B g_n(r) e^{in th}, u = grad phi + curl(psi e_z).
include(joinpath(@__DIR__, "deep_lined.jl"))      # annulus_generator, annulus_K, gauss1d, dft
using SpecialFunctions

dH(n, x) = (besselh(n - 1, 1, x) - besselh(n + 1, 1, x)) / 2

"Radial functions at r = R: values (f, f', f'') normalised so f(R) = 1 (P: wavenumber kp, or harmonic if kp == 0)."
function radial(n, k, R)
    if k == 0
        m = abs(n)
        m == 0 && return (1.0 + 0im, 1 / R + 0im, -1 / R^2 + 0im)        # f = 1 + log(r/R)
        return (1.0 + 0im, -m / R + 0im, m * (m + 1) / R^2 + 0im)        # f = (R/r)^m
    end
    H = besselh(n, 1, k * R); f1 = k * dH(n, k * R) / H
    f2 = -f1 / R - (k^2 - n^2 / R^2)                                      # Bessel ODE
    (1.0 + 0im, f1, f2)
end

"Wall displacement (ur, ut) and traction (srr, srt) of the scattered mode n for unit A (P) and unit B (S): 4x2 matrix."
function scat_mode(n, R; G, nu, rho, w)
    lam_term = nu == 0.5 ? rho * w^2 : (2G * nu / (1 - 2nu)) * rho * w^2 / (2G * nu / (1 - 2nu) + 2G)   # lambda*kp^2
    kp = nu == 0.5 ? 0.0 : w / sqrt((2G * nu / (1 - 2nu) + 2G) / rho)
    ks = w / sqrt(G / rho)
    f, f1, f2 = radial(n, kp, R); g, g1, g2 = radial(n, ks, R)
    r = R; i = im
    # P part (A = 1)
    urA = f1; utA = i * n / r * f
    errA = f2; ettA = f1 / r - n^2 / r^2 * f
    srrA = -lam_term * f + 2G * errA
    grtA = i * n / r * f1 + i * n * (f1 / r - f / r^2) - i * n / r^2 * f
    # S part (B = 1)
    urB = i * n / r * g; utB = -g1
    errB = i * n * (g1 / r - g / r^2)
    srrB = 2G * errB
    grtB = i * n / r * (i * n / r * g) - g2 + g1 / r
    [urA urB; utA utB; srrA srrB; G*grtA G*grtB]
end

"""
    deep_dynamic(uff, sff, R; G, nu, rho, w, El, nul, toR, interface)
uff = (ur, ut), sff = (srr, srt) of the free field on M uniform angles of r = R (complex amplitudes, physical units).
Returns complex N(theta), M(theta) on the same grid, and the total wall ur.
"""
function deep_dynamic(uff, sff, R; G, nu, rho, w, El, nul, toR, interface=:bonded)
    M = length(uff[1])
    ns, Ur = dft(uff[1]); _, Ut = dft(uff[2]); _, Sr = dft(sff[1]); _, St = dft(sff[2])
    W = zeros(ComplexF64, length(ns)); V = similar(W); Q = [zeros(ComplexF64, 2) for _ in ns]
    for (j, n) in enumerate(ns)
        S = scat_mode(n, R; G, nu, rho, w)
        K = annulus_K(n, nul, toR) .* (El / R)                         # traction = K * [ur; ut] (physical units)
        if interface === :bonded
            # [Sr + S3 x; St + S4 x] = K [Ur + S1 x; Ut + S2 x]
            Amat = S[3:4, :] .- K * S[1:2, :]; b = K * [Ur[j], Ut[j]] .- [Sr[j], St[j]]
            x = Amat \ b
            W[j] = Ur[j] + transpose(S[1, :]) * x; V[j] = Ut[j] + transpose(S[2, :]) * x
            Q[j] = K * [W[j], V[j]]
        else
            if abs(n) == 1
                k = 0.0im; kv = im * n
            elseif abs(K[2, 2]) < 1e-10 * abs(K[1, 1])
                k = K[1, 1]; kv = 0.0im
            else
                k = K[1, 1] - K[1, 2] * K[2, 1] / K[2, 2]; kv = -K[2, 1] / K[2, 2]
            end
            # srt_total = 0 ; srr_total = k * ur_total
            Amat = [transpose(S[4, :]); transpose(S[3, :] .- k .* S[1, :])]; b = [-St[j], k * Ur[j] - Sr[j]]
            x = Amat \ b
            W[j] = Ur[j] + transpose(S[1, :]) * x; V[j] = kv * W[j]
            Q[j] = ComplexF64[k * W[j], 0]
        end
    end
    # liner forces in R = 1 units (annulus code), then physical: N * R, M * R^2
    xg, wg = gauss1d(16); t = toR; rs = 1 - t / 2 .+ t / 2 .* xg; ws = wg .* t / 2
    Nn = zeros(ComplexF64, length(ns)); Mn = zeros(ComplexF64, length(ns))
    for (j, n) in enumerate(ns)
        A, hoop = annulus_generator(n, nul)
        y0 = ComplexF64[W[j] / R, V[j] / R, Q[j][1] / El, Q[j][2] / El]
        for (r, wgt) in zip(rs, ws)
            s = El / r * sum(hoop .* (exp(A * log(r)) * y0))
            Nn[j] += wgt * s; Mn[j] += wgt * s * (r - (1 - t / 2))
        end
    end
    th = [2pi * (q - 1) / M for q in 1:M]
    syn(c) = [sum(c[j] * cis(ns[j] * tt) for j in eachindex(ns)) for tt in th]
    (; theta=th, N=syn(Nn) .* R, M=syn(Mn) .* R^2, ur=syn(W), ns, Nn=Nn .* R, Mn=Mn .* R^2)
end
