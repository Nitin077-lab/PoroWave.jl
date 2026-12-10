# Mixed U-W-p element (Taylor-Hood type): Q9 (or Q8) for U and W, continuous Q1 for p.
# Element dof order: [Ux1,Uy1,...,Ux9,Uy9 | Wx1,Wy1,...,Wx9,Wy9 | p1..p4] (p scaled: p = ps * ptilde).
#
# Weak form (time factor e^{-i w t}, d/dt -> -i w):
#  (e(v), s''(U)) - ((aB-n) p, div v) - w^2 (v, mss U + msf W) - i w bD (v, U-W) = <v, (s''-(aB-n)pI)n> + (v,fs)
#  -(n p, div w)  - w^2 (w, msf U + mff W) + i w bD (w, U-W)                    = <w, -n p n>           + (w,ff)
#  -(q, p/M + (aB-n) div U + n div W)                                  = -(q, g)
# PML (complex coordinate stretching): d/dx -> (1/sx) d/dx, d/dy -> (1/sy) d/dy, dA -> sx sy dA.

@inline function shape(shp::Symbol, xi, eta)
    shp === :Q9 ? shape_q9(xi, eta) : shape_q8(xi, eta)
end

"Jacobian at (xi,eta): returns detJ and physical derivatives dN/dx (2 x nn)."
function jacobian(X::AbstractMatrix, dN::AbstractMatrix)
    J11 = J12 = J21 = J22 = 0.0
    @inbounds for k in axes(X, 2)
        J11 += dN[1, k] * X[1, k]; J12 += dN[1, k] * X[2, k]
        J21 += dN[2, k] * X[1, k]; J22 += dN[2, k] * X[2, k]
    end
    det = J11 * J22 - J12 * J21
    dNdx = similar(dN, Float64)
    @inbounds for k in axes(X, 2)
        dNdx[1, k] = (J22 * dN[1, k] - J12 * dN[2, k]) / det
        dNdx[2, k] = (-J21 * dN[1, k] + J11 * dN[2, k]) / det
    end
    det, dNdx
end

"Element pieces (complex, include stretching): Kd (2nn x 2nn elastic skeleton),
Mn (nn x nn scalar mass), Bu, Bw (4 x 2nn), Cpp (4x4, without 1/M), and the equal-order
(pointwise-p) volumetric matrix Kvol_xx used only for the comparison with frozen_uw.f."
function biot_parts(X::AbstractMatrix, lam, G, ab, n; stretch=nothing, nq=3, shp=nothing)
    shp === nothing && (shp = autoshp(X))
    nn = size(X, 2); nd = 2nn
    Kd = zeros(ComplexF64, nd, nd); Mn = zeros(ComplexF64, nn, nn)
    Bu = zeros(ComplexF64, 4, nd); Bw = zeros(ComplexF64, 4, nd); Cpp = zeros(ComplexF64, 4, 4)
    KvUU = zeros(ComplexF64, nd, nd); KvUW = zeros(ComplexF64, nd, nd); KvWW = zeros(ComplexF64, nd, nd)
    dv = zeros(ComplexF64, nd)
    minJ = Inf
    for (xi, eta, w) in gauss2d(nq)
        N, dN = shape(shp, xi, eta)
        detJ, dNdx = jacobian(X, dN)
        minJ = min(minJ, detJ)
        detJ > 0 || error("non-positive Jacobian $detJ in element")
        sx = sy = one(ComplexF64)
        if stretch !== nothing
            x = sum(N[k] * X[1, k] for k in 1:nn); y = sum(N[k] * X[2, k] for k in 1:nn)
            sx, sy = stretch(x, y)
        end
        wt = detJ * w * sx * sy
        Np = shape_q1(xi, eta)
        @inbounds for a in 1:nn
            dv[2a-1] = dNdx[1, a] / sx; dv[2a] = dNdx[2, a] / sy
        end
        @inbounds for a in 1:nn, b in 1:nn
            ax, ay = dv[2a-1], dv[2a]; bx, by = dv[2b-1], dv[2b]
            Kd[2a-1, 2b-1] += ((lam + 2G) * ax * bx + G * ay * by) * wt
            Kd[2a-1, 2b] += (lam * ax * by + G * ay * bx) * wt
            Kd[2a, 2b-1] += (lam * ay * bx + G * ax * by) * wt
            Kd[2a, 2b] += ((lam + 2G) * ay * by + G * ax * bx) * wt
            Mn[a, b] += N[a] * N[b] * wt
        end
        @inbounds for i in 1:4, j in 1:nd
            Bu[i, j] += Np[i] * (ab - n) * dv[j] * wt
            Bw[i, j] += Np[i] * n * dv[j] * wt
        end
        @inbounds for i in 1:4, j in 1:4
            Cpp[i, j] += Np[i] * Np[j] * wt
        end
        @inbounds for i in 1:nd, j in 1:nd
            dd = dv[i] * dv[j] * wt
            KvUU[i, j] += (ab - n)^2 * dd; KvUW[i, j] += n * (ab - n) * dd; KvWW[i, j] += n^2 * dd
        end
    end
    (; Kd, Mn, Bu, Bw, Cpp, KvUU, KvUW, KvWW, minJ)
end

blockmass(Mn) = kron(Mn, Matrix{ComplexF64}(I, 2, 2))

"Mixed element dynamic matrix S = K - w^2 M - i w C (+ p coupling), complex symmetric.
Pressure-free material (M = 0): returns the 4nn x 4nn U-W matrix without p."
function biot_matrix(X::AbstractMatrix, m::Union{Biot,EQBiot}, omega; stretch=nothing, nq=3, ps=1.0, shp=nothing)
    P = biot_parts(X, lame(m), m.G, m.alpha, m.n; stretch=stretch, nq=nq, shp=shp)
    nn = size(X, 2); nd = 2nn
    Mb = blockmass(P.Mn); w = omega; b = drag(m, w)
    muu,muw,mwu,mww=inertia_blocks(m)
    pf = pressure_free(m)
    nt = pf ? 2nd : 2nd + 4
    S = zeros(ComplexF64, nt, nt)
    iu = 1:nd; iw = nd+1:2nd
    S[iu, iu] .= P.Kd .- (w^2 * muu + im * w * b) .* Mb
    S[iu, iw] .= (im * w * b - w^2 * muw) .* Mb
    S[iw, iu] .= (im * w * b - w^2 * mwu) .* Mb
    S[iw, iw] .= -(w^2 * mww + im * w * b) .* Mb
    if !pf
        ip = 2nd+1:2nd+4
        S[iu, ip] .= -ps .* transpose(P.Bu); S[iw, ip] .= -ps .* transpose(P.Bw)
        S[ip, iu] .= -ps .* P.Bu; S[ip, iw] .= -ps .* P.Bw
        S[ip, ip] .= -(ps^2 * m.invM) .* P.Cpp
    end
    S
end

"Single-phase elastic Q9 element: K - w^2 M (2nn x 2nn)."
function elastic_matrix(X::AbstractMatrix, m::Union{Elastic,ViscoElastic}, omega; stretch=nothing, nq=3, shp=nothing)
    P = biot_parts(X, lame(m), m.G, 0.0, 0.0; stretch=stretch, nq=nq, shp=shp)
    P.Kd .- (omega^2 * m.rho) .* blockmass(P.Mn)
end

"Consistent element load for body forces fs(x,y), ff(x,y) (2-vectors) and constraint source g(x,y)
(the constraint reads p/M + (aB-n) div U + n div W = g)."
function biot_load(X::AbstractMatrix, m::Biot, fs, ff, gsrc; nq=4, ps=1.0, shp=nothing)
    shp === nothing && (shp = autoshp(X))
    nn = size(X, 2); nd = 2nn
    pf = pressure_free(m)
    F = zeros(ComplexF64, pf ? 2nd : 2nd + 4)
    for (xi, eta, w) in gauss2d(nq)
        N, dN = shape(shp, xi, eta)
        detJ, _ = jacobian(X, dN)
        x = sum(N[k] * X[1, k] for k in 1:nn); y = sum(N[k] * X[2, k] for k in 1:nn)
        wt = detJ * w
        a = fs(x, y); c = ff(x, y)
        for k in 1:nn
            F[2k-1] += N[k] * a[1] * wt; F[2k] += N[k] * a[2] * wt
            F[nd+2k-1] += N[k] * c[1] * wt; F[nd+2k] += N[k] * c[2] * wt
        end
        if !pf
            Np = shape_q1(xi, eta); gv = gsrc(x, y)
            for i in 1:4
                F[2nd+i] += -ps * Np[i] * gv * wt
            end
        end
    end
    F
end

"Fields at local point (xi,eta) of a soil element from its local solution vector ue
(order as the element matrix, p entries scaled). Returns U, W, gradU, divW, p, s'' and total s."
function biot_point(X::AbstractMatrix, m::Union{Biot,EQBiot}, ue::AbstractVector, xi, eta; ps=1.0, shp=nothing)
    shp === nothing && (shp = autoshp(X))
    nn = size(X, 2); nd = 2nn
    N, dN = shape(shp, xi, eta)
    _, dNdx = jacobian(X, dN)
    U = zeros(ComplexF64, 2); W = zeros(ComplexF64, 2); gU = zeros(ComplexF64, 2, 2); divW = 0.0im
    for k in 1:nn
        ux, uy = ue[2k-1], ue[2k]; wx, wy = ue[nd+2k-1], ue[nd+2k]
        U[1] += N[k] * ux; U[2] += N[k] * uy; W[1] += N[k] * wx; W[2] += N[k] * wy
        gU[1, 1] += dNdx[1, k] * ux; gU[1, 2] += dNdx[2, k] * ux
        gU[2, 1] += dNdx[1, k] * uy; gU[2, 2] += dNdx[2, k] * uy
        divW += dNdx[1, k] * wx + dNdx[2, k] * wy
    end
    p = 0.0im
    if !pressure_free(m)
        Np = shape_q1(xi, eta)
        p = ps * sum(Np[i] * ue[2nd+i] for i in 1:4)
    end
    lam, G = lame(m), m.G
    dv = gU[1, 1] + gU[2, 2]
    s2 = (lam * dv + 2G * gU[1, 1], lam * dv + 2G * gU[2, 2], G * (gU[1, 2] + gU[2, 1]))
    st = (s2[1] - m.alpha * p, s2[2] - m.alpha * p, s2[3])
    x = sum(N[k] * X[1, k] for k in 1:nn); y = sum(N[k] * X[2, k] for k in 1:nn)
    (; x, y, U, W, gU, divW, p, s2, st)
end

function elastic_point(X::AbstractMatrix, m::Elastic, ue::AbstractVector, xi, eta; shp=nothing)
    shp === nothing && (shp = autoshp(X))
    nn = size(X, 2)
    N, dN = shape(shp, xi, eta)
    _, dNdx = jacobian(X, dN)
    U = zeros(ComplexF64, 2); gU = zeros(ComplexF64, 2, 2)
    for k in 1:nn
        ux, uy = ue[2k-1], ue[2k]
        U[1] += N[k] * ux; U[2] += N[k] * uy
        gU[1, 1] += dNdx[1, k] * ux; gU[1, 2] += dNdx[2, k] * ux
        gU[2, 1] += dNdx[1, k] * uy; gU[2, 2] += dNdx[2, k] * uy
    end
    lam, G = lame(m), m.G
    dv = gU[1, 1] + gU[2, 2]
    s = (lam * dv + 2G * gU[1, 1], lam * dv + 2G * gU[2, 2], G * (gU[1, 2] + gU[2, 1]))
    x = sum(N[k] * X[1, k] for k in 1:nn); y = sum(N[k] * X[2, k] for k in 1:nn)
    (; x, y, U, W=U, gU, divW=dv, p=0.0im, s2=s, st=s)
end
