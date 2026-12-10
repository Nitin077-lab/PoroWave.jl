# Closed-form harmonic Biot solutions for the drained-boundary gates (A2), same material model as the FE
# (U-W, zero added mass, e^{-i w t}). P-type modes from biot_pmodes: U = grad(phi), W = r U, p = sig phi.
using SpecialFunctions: besselhx, besselj0, besselj1, bessely0, bessely1

"""
1-D column 0 >= y >= -L (vertical motion): base y = -L moves with U = W = ub (rigid impermeable base);
top y = 0 traction free and drained (p = 0) or sealed (W = U). Returns a function y -> (U, W, p, s_yy).
"""
function column_solution(m::Biot, omega, L; ub=1.0 + 0im, top=:drained)
    modes = biot_pmodes(m, omega)
    lam2G = lame(m) + 2m.G
    # basis: e^{+kap^(1/2) y} (decays downward from the top) and e^{-k (y + L)} (decays upward from the base)
    ks = [decay(-kap) for (kap, _, _) in modes]      # exp(i k y) -> exp(q y), q^2 = -kap  (Re q > 0)
    funcs = Vector{Function}()
    cols = Tuple{ComplexF64,ComplexF64,ComplexF64,Int}[]   # (q, r, sig, branch: +1 top, -1 base)
    for (j, (kap, r, sg)) in enumerate(modes)
        push!(cols, (ks[j], r, sg, +1)); push!(cols, (ks[j], r, sg, -1))
    end
    function basis(c, y)
        q, r, sg, br = c
        e = br == 1 ? exp(q * y) : exp(-q * (y + L))
        dphi = br == 1 ? q * e : -q * e                  # phi = e / ... : U = phi'
        d2phi = q^2 * e
        U = dphi; W = r * U; p = sg * e
        syy = lam2G * d2phi - m.alpha * p                # 1-D: div U = phi'' (lam + 2G) phi'' = s''_yy
        (U, W, p, syy)
    end
    A = zeros(ComplexF64, 4, 4); b = zeros(ComplexF64, 4)
    for (j, c) in enumerate(cols)
        t = basis(c, 0.0); bt = basis(c, -L)
        A[1, j] = t[4]
        A[2, j] = top === :drained ? t[3] : t[2] - t[1]
        A[3, j] = bt[1]; A[4, j] = bt[2]
    end
    b[3] = ub; b[4] = ub
    cvec = A \ b
    y -> begin
        v = [basis(c, y) for c in cols]
        Tuple(sum(cvec[j] * v[j][i] for j in 1:4) for i in 1:4)
    end
end

"""
Radial (n = 0) annulus R <= r <= Ro: outer U_r, W_r prescribed; cavity wall drained (p = 0) and either traction
free (unlined) or bonded to an elastic liner R-t..R with a free inner surface (draining liner: p = 0 at r = R). The liner
includes its inertia (axisymmetric ring, Bessel basis J1(k r), Y1(k r), k = omega sqrt(rho/(lam+2G)); 4 % of the thrust
at 55 Hz for E = 26 GPa, R = 2 m).
Hankel basis scaled at the boundary where each function is O(1). Returns r -> (u_r, W_r, p, s_rr, s_tt) for the
soil and r -> (u_r, s_rr, s_tt) for the liner.
"""
function radial_drained_solution(m::Biot, omega, R, Ro; uo, wo, liner=nothing, t=0.0)
    modes = biot_pmodes(m, omega)
    lam, G = lame(m), m.G
    cols = Tuple{ComplexF64,ComplexF64,ComplexF64,Int}[]
    for (kap, r, sg) in modes
        κ = sqrt(kap); imag(κ) < 0 && (κ = -κ)
        push!(cols, (κ, r, sg, 1)); push!(cols, (κ, r, sg, 2))
    end
    # scaled Hankel: H^(s)_nu(k r) / H^(s)_0(k r_s), r_1 = R, r_2 = Ro
    function hs(nu, κ, s, r)
        rs = s == 1 ? R : Ro
        s == 1 ? besselhx(nu, 1, κ * r) / besselhx(0, 1, κ * rs) * exp(im * κ * (r - rs)) :
                 besselhx(nu, 2, κ * r) / besselhx(0, 2, κ * rs) * exp(-im * κ * (r - rs))
    end
    function basis(c, r)
        κ, rr, sg, s = c
        H0 = hs(0, κ, s, r); H1 = hs(1, κ, s, r)
        phi = H0; dphi = -κ * H1; d2phi = -κ^2 * (H0 - H1 / (κ * r))
        U = dphi; W = rr * U; p = sg * phi
        divU = -κ^2 * phi
        srr = lam * divU + 2G * d2phi - m.alpha * p
        stt = lam * divU + 2G * dphi / r - m.alpha * p
        (U, W, p, srr, stt)
    end
    nl = liner === nothing ? 0 : 2
    n = 4 + nl
    A = zeros(ComplexF64, n, n); b = zeros(ComplexF64, n)
    for (j, c) in enumerate(cols)
        o = basis(c, Ro); w = basis(c, R)
        A[1, j] = o[1]; A[2, j] = o[2]; A[3, j] = w[3]; A[4, j] = w[4]
        nl > 0 && (A[5, j] = w[1])
    end
    b[1] = uo; b[2] = wo
    # liner basis with inertia: u = a J1(k r)/J1(k R) + c Y1(k r)/Y1(k R); s_rr = (ll+2gl) u' + ll u/r, s_tt = ll u' + (ll+2gl) u/r
    function lbasis(r)
        ll, gl = lame(liner), liner.G; kl = omega * sqrt(liner.rho / (ll + 2gl))
        z = kl * r; sJ = besselj1(kl * R); sY = bessely1(kl * R)
        u = (besselj1(z) / sJ, bessely1(z) / sY)
        du = (kl * (besselj0(z) - besselj1(z) / z) / sJ, kl * (bessely0(z) - bessely1(z) / z) / sY)
        srr = ((ll + 2gl) * du[1] + ll * u[1] / r, (ll + 2gl) * du[2] + ll * u[2] / r)
        stt = (ll * du[1] + (ll + 2gl) * u[1] / r, ll * du[2] + (ll + 2gl) * u[2] / r)
        (u, srr, stt)
    end
    if liner !== nothing
        ri = R - t
        uR, sR, _ = lbasis(R); _, si, _ = lbasis(ri)
        A[4, 5] = -sR[1]; A[4, 6] = -sR[2]                  # s_rr soil - s_rr liner = 0
        A[5, 5] = -uR[1]; A[5, 6] = -uR[2]                  # u soil - u liner = 0
        A[6, 5] = si[1]; A[6, 6] = si[2]                    # free inner surface
    end
    cv = A \ b
    soil = r -> (v = [basis(c, r) for c in cols]; Tuple(sum(cv[j] * v[j][i] for j in 1:4) for i in 1:5))
    lin = liner === nothing ? nothing : (r -> begin
        (u, srr, stt) = lbasis(r); a = cv[5]; c = cv[6]
        (a * u[1] + c * u[2], a * srr[1] + c * srr[2], a * stt[1] + c * stt[2])
    end)
    (; soil, liner=lin, cond=cond(A))
end
