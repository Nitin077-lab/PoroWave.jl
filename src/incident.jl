# Exact plane Rayleigh wave of the half-space y <= 0 for the SAME material as the FE model
# (Biot U-W, Biot pressure-free M = 0, or single-phase elastic).
# Convention: fields ~ exp(i k x + q y - i w t), Re q > 0 (decay with depth).
# Potentials: P-type mode j: U = grad(phi_j), W = r_j U, Pf = Q[(a-n)divU + n divW] = -sig_j phi_j;
#             S mode: U = (-d/dy, d/dx) psi, W = r_s U.  Pore pressure p = -Pf; total stress s = s'' + a Pf I.

"""
P-type modes of the Biot medium in terms of the RELATIVE fluid motion s = W/U - 1: vector of (kappa = k_p^2, s, sig)
with W = (1 + s) U and Pf = -sig*phi. Augmented pencil (handles 1/M = 0): A v - a sig = kappa D v ; invM sig = kappa a'v,
written with v = (1, 1 + s):
    (1) w^2 ms - kappa d - i w b s - a1 sig = 0,   (2) (w^2 mf + i w b) s = a2 sig - w^2 mf,   (3) invM sig = kappa (aB + a2 s).
With tortuosity: A = w^2 [mss msf; msf mff] + i w b [1 -1; -1 1], (1) reads w^2 ms - kappa d + A12 s - a1 sig = 0 and
(2) A22 s = a2 sig - w^2 mf (A11 + A12 = w^2 ms and A21 + A22 = w^2 mf exactly).
Cancellation-free for large drag (b ~ 1e15 at k_D = 1e-12): det A = w^4 [ms mf tau + mf^2 (tau-1)] + i w^3 b (ms + mf) is used in closed form
(the product form A11 A22 - A12 A21 subtracts two (w b)^2 terms and loses ~10 digits), and s is computed directly instead
of r - 1. Checked against a 256-bit referee: Im k of the sealed Rayleigh root correct to 1e-3 at k_D = 1e-12 (was 1e7 off).
"""
function biot_pmodes_rel(m::Union{Biot,EQBiot}, w)
    m.inertia===:up && return up_pmodes_rel(m,w)
    b = drag(m, w); d = lame(m) + 2m.G; a1 = m.alpha - m.n; a2 = m.n; al = m.alpha
    Ms = ms(m); Mf = mf(m); Mss = mss(m); Msf = msf(m); Mff = mff(m)
    D2 = w^2 * Mff + im * w * b                        # A22
    A12 = w^2 * Msf - im * w * b
    detA = w^4 * (Ms * Mf * m.tau + Mf^2 * (m.tau - 1)) + im * w^3 * b * (Ms + Mf)   # A11 A22 - A12^2, closed form
    if pressure_free(m)
        return [(detA / (d * D2), -w^2 * Mf / D2, 0.0im)]
    end
    iM = m.invM
    c2 = d * a2^2
    c1 = -(w^2 * (Mss * a2^2 - 2Msf * a1 * a2 + Mff * a1^2) + im * w * b * al^2) - d * iM * D2
    c0 = iM * detA
    sq = sqrt(c1^2 - 4c2 * c0)
    qq = abs(c1 + sq) >= abs(c1 - sq) ? -(c1 + sq) / 2 : -(c1 - sq) / 2
    kaps = (qq / c2, qq == 0 ? 0.0im : c0 / qq)
    out = Tuple{ComplexF64,ComplexF64,ComplexF64}[]
    for kap in kaps
        if iM == 0
            if kap == 0                       # harmonic (incompressible fast) mode: rows (1), (2) with kappa = 0
                v = ComplexF64[A12 -a1; D2 -a2] \ ComplexF64[-w^2 * Ms, -w^2 * Mf]
                s, sg = v[1], v[2]
            else                              # (3): aB + a2 s = 0
                s = -al / a2; sg = (D2 * s + w^2 * Mf) / a2
            end
        else
            s = (a2 * kap * al / iM - w^2 * Mf) / (D2 - a2^2 * kap / iM)
            sg = kap * (al + a2 * s) / iM
        end
        push!(out, (ComplexF64(kap), ComplexF64(s), ComplexF64(sg)))
    end
    sort!(out, by=t -> abs(t[1]))
    @assert length(out) == 2 "expected two P-type modes, got $(length(out))"
    out
end
"P-type modes as (kappa, r = W/U, sig) (API of analytic_biot.jl); see biot_pmodes_rel."
biot_pmodes(m::Union{Biot,EQBiot}, w) = [(kap, 1 + s, sg) for (kap, s, sg) in biot_pmodes_rel(m, w)]

"S mode: (ks^2, rs = W/U, ss = rs - 1), cancellation-free: 1 - rs = w^2 mf / A22, ks^2 = (w^2 ms + A12 ss) / G."
function biot_smode(m::Union{Biot,EQBiot}, w)
    if m.inertia===:up
        ss=im*w*mf(m)/drag(m)
        return (w^2*density(m)/m.G,1+ss,ss)
    end
    b = drag(m, w)
    D2 = w^2 * mff(m) + im * w * b; A12 = w^2 * msf(m) - im * w * b
    ss = -w^2 * mf(m) / D2
    ((w^2 * ms(m) + A12 * ss) / m.G, 1 + ss, ss)
end

"Inertia + drag matrix of the plane-wave equations: A = w^2 [mss msf; msf mff] + i w bD [1 -1; -1 1] (symmetric)."
function biot_Amat(m::Biot, w)
    b = drag(m, w)
    a,c,d,e=inertia_blocks(m)
    ComplexF64[w^2*a+im*w*b w^2*c-im*w*b; w^2*d-im*w*b w^2*e+im*w*b]
end

@inline function decay(z::Number)
    q = sqrt(complex(z))
    real(q) < 0 ? -q : q
end

struct PlaneWave{M}
    k::ComplexF64
    omega::Float64
    q::Vector{ComplexF64}
    U::Vector{Vector{ComplexF64}}   # mode amplitude vectors (amplitude included)
    W::Vector{Vector{ComplexF64}}
    Pf::Vector{ComplexF64}
    lam::Float64
    G::Float64
    alpha::Float64
    hydraulic::Symbol
    residual::Float64
    medium::M
end
PlaneWave(k, omega, q, U, W, Pf, lam, G, alpha, hydraulic, residual, medium::M) where {M} =
    PlaneWave{M}(k, omega, q, U, W, Pf, lam, G, alpha, hydraulic, residual, medium)

"Mode table: list of (kind, kappa, s = W/U - 1, sig) with kind :P or :S."
function mode_table(m::Biot, w)
    t = [(:P, kap, s, sg) for (kap, s, sg) in biot_pmodes_rel(m, w)]
    ks2, _, ss = biot_smode(m, w)
    push!(t, (:S, ks2, ss, 0.0im)); t
end
function mode_table(m::Elastic, w)
    lam = lame(m)
    [(:P, m.rho * w^2 / (lam + 2m.G), 0.0im, 0.0im), (:S, m.rho * w^2 / m.G, 0.0im, 0.0im)]
end
ncond(m::Biot) = pressure_free(m) ? 2 : 3
ncond(::Elastic) = 2
alpha_of(m::Biot) = m.alpha
alpha_of(::Elastic) = 0.0

"Unit-amplitude mode vectors at wavenumber k: (q, U, W, Pf, W - U) with W - U = s U computed without cancellation."
function mode_vectors(tab, k)
    map(tab) do (kind, kap, s, sg)
        q = decay(k^2 - kap)
        U = kind === :P ? ComplexF64[im*k, q] : ComplexF64[-q, im*k]
        (q, U, (1 + s) .* U, kind === :P ? -sg : 0.0im, s .* U)
    end
end

function surface_matrix(m, tab, k, hydraulic)
    hydraulic in (:sealed, :drained) || throw(ArgumentError("Unknown surface hydraulics: $hydraulic"))
    mv = mode_vectors(tab, k)
    lam, G, al = lame(m), m.G, alpha_of(m)
    nc = ncond(m)
    S = zeros(ComplexF64, nc, length(tab))
    for (j, (q, U, W, Pf, Wrel)) in enumerate(mv)
        divU = im * k * U[1] + q * U[2]
        S[1, j] = lam * divU + 2G * q * U[2] + al * Pf          # total s_yy
        S[2, j] = G * (q * U[1] + im * k * U[2])                # s_xy
        if nc == 3
            S[3, j] = hydraulic === :sealed ? Wrel[2] * G : Pf   # (W - U).n = 0 or p = 0, scaled to stress units
        end
    end
    S
end

"""
    rayleigh(m, omega; hydraulic=:sealed, ux0=1.0+0im, k0=nothing)

Rayleigh root and eigenvector. Normalized so that U_x(x=0, y=0) = ux0.
"""
function rayleigh(m, omega; hydraulic=:sealed, ux0=1.0 + 0im, k0=nothing, verbose=false, maxiter=100)
    isfinite(omega) && omega > 0 || throw(ArgumentError("Rayleigh frequency must be finite and positive"))
    hydraulic in (:sealed, :drained) || throw(ArgumentError("Unknown surface hydraulics: $hydraulic"))
    isfinite(ux0) || throw(ArgumentError("Incident amplitude must be finite"))
    maxiter isa Integer && maxiter > 0 || throw(ArgumentError("maxiter must be a positive integer"))
    tab = mode_table(m, omega)
    ks2 = tab[end][2]
    ks = sqrt(ks2); real(ks) < 0 && (ks = -ks)
    k = ComplexF64(k0 === nothing ? ks / 0.93 : k0)
    isfinite(k) && real(k) > 0 || throw(ArgumentError("Initial wavenumber must be finite with positive real part"))
    # constant column scaling (keeps det holomorphic in k)
    S0 = surface_matrix(m, tab, k, hydraulic)
    cs = [1 / norm(S0[:, j]) for j in 1:size(S0, 2)]
    f(kk) = det(surface_matrix(m, tab, kk, hydraulic) .* transpose(cs))
    converged = false
    for it in 1:maxiter
        fk = f(k)
        hh = 1e-6 * abs(k)
        df = (f(k + hh) - f(k - hh)) / (2hh)
        isfinite(fk) && isfinite(df) && abs(df) > 0 || error("Rayleigh Newton has a nonfinite or singular derivative")
        dk = -fk / df
        # damped step
        lam_ = 1.0
        while abs(f(k + lam_ * dk)) > abs(fk) && lam_ > 1e-4
            lam_ /= 2
        end
        k += lam_ * dk
        verbose && println("it $it k=$k |f|=$(abs(fk))")
        if abs(dk) < 1e-14 * abs(k)
            converged = true
            break
        end
    end
    converged || error("Rayleigh Newton did not converge in $maxiter iterations")
    isfinite(k) && real(k) > 0 && imag(k) >= -1e-12 * abs(k) || error("Rayleigh root is not on the forward attenuating branch")
    S = surface_matrix(m, tab, k, hydraulic)
    rn = [norm(S[i, :]) for i in 1:size(S, 1)]
    # null vector of the row- AND column-scaled matrix: the slow P mode's pressure column can be 1e5 times the
    # others at small k_D, and a row-scaled SVD alone then satisfies the drained condition p(0) = 0 only to ~1e-4 of
    # the pressure at depth; the column scaling (as in f above) balances the modes (1e-11 after the change).
    cs2 = [1 / norm(S[:, j]) for j in 1:size(S, 2)]
    F = svd((S ./ rn) .* transpose(cs2))
    A = F.V[:, end] .* cs2
    mv = mode_vectors(tab, k)
    ux = sum(A[j] * mv[j][2][1] for j in eachindex(mv))
    isfinite(ux) && abs(ux) > 0 || error("Cannot normalize a Rayleigh mode with zero/nonfinite surface Ux")
    res = norm((S ./ rn) * A) / norm(A)
    # Fixed dimensionless acceptance guard; do not return an unchecked approximate root.
    isfinite(res) && res <= 1e-9 || error("Rayleigh scaled boundary residual exceeds 1e-9: $res")
    all(v -> isfinite(v[1]) && real(v[1]) > 0, mv) || error("Rayleigh depth modes do not decay in the lower half-space")
    A .*= ux0 / ux
    PlaneWave(k, omega, [v[1] for v in mv], [A[j] .* mv[j][2] for j in eachindex(mv)],
              [A[j] .* mv[j][3] for j in eachindex(mv)], [A[j] * mv[j][4] for j in eachindex(mv)],
              lame(m), m.G, alpha_of(m), hydraulic, res, m)
end

"Incident field at (x,y): U, W, gradU (2x2, [i,j] = dU_i/dx_j), divW, p, s'' and total s (xx,yy,xy)."
function field(rw::PlaneWave, x, y)
    U = zeros(ComplexF64, 2); W = zeros(ComplexF64, 2); gU = zeros(ComplexF64, 2, 2)
    divW = 0.0im; Pf = 0.0im; k = rw.k
    for j in eachindex(rw.q)
        e = exp(im * k * x + rw.q[j] * y)
        U .+= rw.U[j] .* e; W .+= rw.W[j] .* e
        gU[:, 1] .+= (im * k) .* rw.U[j] .* e; gU[:, 2] .+= rw.q[j] .* rw.U[j] .* e
        divW += (im * k * rw.W[j][1] + rw.q[j] * rw.W[j][2]) * e
        Pf += rw.Pf[j] * e
    end
    dv = gU[1, 1] + gU[2, 2]
    s2 = (rw.lam * dv + 2rw.G * gU[1, 1], rw.lam * dv + 2rw.G * gU[2, 2], rw.G * (gU[1, 2] + gU[2, 1]))
    st = (s2[1] + rw.alpha * Pf, s2[2] + rw.alpha * Pf, s2[3])
    (; U, W, gU, divW, p=-Pf, s2, st)
end

"Angular frequency giving Re(k) = ktarget (secant on omega)."
function omega_for_k(m, ktarget; hydraulic=:sealed, w0=nothing, maxiter=50)
    isfinite(ktarget) && ktarget > 0 || throw(ArgumentError("Target wavenumber must be finite and positive"))
    maxiter isa Integer && maxiter > 0 || throw(ArgumentError("maxiter must be a positive integer"))
    G = m.G; rho = density(m)
    w = w0 === nothing ? 0.93 * ktarget * sqrt(G / rho) : w0
    isfinite(w) && w > 0 || throw(ArgumentError("Initial frequency must be finite and positive"))
    w1 = w * 1.01
    f(ww) = real(rayleigh(m, ww; hydraulic=hydraulic).k) - ktarget
    f0, f1 = f(w), f(w1)
    for _ in 1:maxiter
        abs(f1) < 1e-13 * ktarget && return w1
        isfinite(f1 - f0) && f1 != f0 || error("Frequency secant has a singular slope")
        w2 = w1 - f1 * (w1 - w) / (f1 - f0)
        w, f0 = w1, f1
        w1, f1 = w2, f(w2)
    end
    abs(f1) < 1e-13 * ktarget || error("Frequency secant did not meet the 1e-13 relative target in $maxiter iterations")
    w1
end

"Relative-acceleration-free P roots in U-W variables; independently checked in u-p variables."
function up_pmodes_rel(m::Union{Biot,EQBiot},w)
    b=drag(m);d=lame(m)+2m.G;n=m.n;al=m.alpha;iM=m.invM;rho=density(m)
    D2=im*w*b
    pressure_free(m) && return [(ComplexF64(w^2*rho/d),im*w*mf(m)/b,0im)]
    c2=d*n^2
    c1=-w^2*n^2*(rho-al*m.rho_f)-im*w*b*(al^2+d*iM)
    c0=im*w^3*b*rho*iM
    sq=sqrt(c1^2-4c2*c0);q=abs(c1+sq)>=abs(c1-sq) ? -(c1+sq)/2 : -(c1-sq)/2
    out=Tuple{ComplexF64,ComplexF64,ComplexF64}[]
    for kap in (q/c2,q==0 ? 0im : c0/q)
        if iM==0
            if kap==0
                v=ComplexF64[-im*w*b -(al-n);D2 -n]\ComplexF64[-w^2*ms(m),-w^2*mf(m)]
                s,sg=v
            else
                s=-al/n;sg=(D2*s+w^2*mf(m))/n
            end
        else
            s=(n*kap*al/iM-w^2*mf(m))/(D2-n^2*kap/iM)
            sg=kap*(al+n*s)/iM
        end
        push!(out,(kap,s,sg))
    end
    sort!(out;by=t->abs(t[1]))
end
