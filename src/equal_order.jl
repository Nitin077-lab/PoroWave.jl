# Equal-order Q8 U-W element identical to the production Abaqus UEL (frozen_uw.f, UWBASE) and its v2
# variant (uel_v2/uw_v2.f), plus the CPE8R-type liner element and real K, C, M assembly (time domain).
#
# UWQ8: eight-node serendipity, 3x3 Gauss, 32 dofs [Ux1,Uy1..Ux8,Uy8 | Wx1,Wy1..Wx8,Wy8] (UWBASE ordering),
#   no pressure unknown, p evaluated pointwise: p = -M[(aB-n) div U + n div W]  (compression positive;
#   the UEL stores Pf = -p).  K = [Kd + M(aB-n)^2 dd, M n(aB-n) dd; sym, M n^2 dd],
#   M = diag(ms, mf) (x) Mn, C = bD [Mn -Mn; -Mn Mn] + a0 M + a1 K   (absorbing-layer damping, uw_v2 PROPS 11-12).
# ElasticQ8R: 8-node plane strain, 2x2 (reduced) stiffness as Abaqus CPE8R; consistent mass with `nq_mass` (3x3 default).

struct UWQ8
    b::Biot
    a0::Float64      # mass-proportional damping coefficient [1/s] (both phases)
    a1::Float64      # stiffness-proportional damping coefficient [s] (full Biot K)
end
UWQ8(b::Biot; a0=0.0, a1=0.0) = (b.inertia===:full || error("up is qualified only for the mixed frequency-domain path"); isfinite(1 / b.invM) || error("UWQ8 needs a finite Biot modulus (equal order)");
                                 b.tau == 1 || error("the equal-order UEL has no tortuosity (tau = 1)"); UWQ8(b, a0, a1))
with_damping(m::UWQ8; a0=m.a0, a1=m.a1) = UWQ8(m.b, a0, a1)

struct ElasticQ8R
    e::Elastic
    nq_mass::Int
    a0::Float64
    a1::Float64
end
ElasticQ8R(e::Elastic; nq_mass=3, a0=0.0, a1=0.0) = ElasticQ8R(e, nq_mass, a0, a1)

# material traits used by dofs / drm / postprocessing
isbiot(::Biot) = true
isbiot(::UWQ8) = true
isbiot(::EQBiot) = true
isbiot(::DampedBiot) = true
isbiot(_) = false
haspdofs(m::Biot) = !pressure_free(m)
haspdofs(m::EQBiot) = !pressure_free(m)
haspdofs(m::DampedBiot) = haspdofs(m.b)
haspdofs(_) = false
soilbiot(m::Biot) = m
soilbiot(m::UWQ8) = m.b
relative_inertia(m::UWQ8) = relative_inertia(m.b)
relative_inertia(::ElasticQ8R) = true
density(m::UWQ8) = density(m.b)
density(m::ElasticQ8R) = m.e.rho

@inline autoshp(X::AbstractMatrix) = size(X, 2) == 8 ? :Q8 : :Q9

"Real (or complex with PML stretch) K, C, M of the equal-order Q8 U-W element (UWBASE)."
function uwq8_KCM(X::AbstractMatrix, m::UWQ8; stretch=nothing, nq=3)
    b = m.b
    b.inertia===:full || error("up requires the mixed frequency-domain path")
    Q = 1 / b.invM       # 0 for the pressure-free path
    pp = biot_parts(X, lame(b), b.G, b.alpha, b.n; stretch=stretch, nq=nq, shp=:Q8)
    Mb = blockmass(pp.Mn)
    K = [pp.Kd.+Q.*pp.KvUU Q.*pp.KvUW; Q.*transpose(pp.KvUW) Q.*pp.KvWW]
    Z = zero(Mb)
    M = [ms(b).*Mb Z; Z mf(b).*Mb]
    require_constant_drag(b, "The equal-order K-C-M element")
    C = drag(b) .* [Mb -Mb; -Mb Mb]
    m.a0 != 0 && (C .+= m.a0 .* M)
    m.a1 != 0 && (C .+= m.a1 .* K)
    stretch === nothing ? (real(K), real(C), real(M)) : (K, C, M)
end

function q8r_KCM(X::AbstractMatrix, m::ElasticQ8R; stretch=nothing)
    e = m.e
    Pk = biot_parts(X, lame(e), e.G, 0.0, 0.0; stretch=stretch, nq=2, shp=:Q8)
    Pm = biot_parts(X, lame(e), e.G, 0.0, 0.0; stretch=stretch, nq=m.nq_mass, shp=:Q8)
    K = Pk.Kd; M = e.rho .* blockmass(Pm.Mn)
    C = m.a0 .* M .+ m.a1 .* K
    stretch === nothing ? (real(K), real(C), real(M)) : (K, C, M)
end

"Element K, C, M (time-domain matrices; S = K - i w C - w^2 M) for any material."
function element_KCM(X::AbstractMatrix, m; ps=1.0, nq=3, stretch=nothing)
    if m isa UWQ8
        return uwq8_KCM(X, m; stretch=stretch, nq=nq)
    elseif m isa DampedBiot
        K, C, M = element_KCM(X, m.b; ps=ps, nq=nq, stretch=stretch)
        m.a0 != 0 && (C = C .+ m.a0 .* M)
        return K, C, M
    elseif m isa ElasticQ8R
        return q8r_KCM(X, m; stretch=stretch)
    elseif m isa Elastic
        P = biot_parts(X, lame(m), m.G, 0.0, 0.0; stretch=stretch, nq=nq, shp=autoshp(X))
        K = P.Kd; M = m.rho .* blockmass(P.Mn)
        return stretch === nothing ? (real(K), zero(real(K)), real(M)) : (K, zero(K), M)
    elseif m isa Biot
        P = biot_parts(X, lame(m), m.G, m.alpha, m.n; stretch=stretch, nq=nq, shp=autoshp(X))
        nn = size(X, 2); nd = 2nn
        require_constant_drag(m, "element_KCM")
        Mb = blockmass(P.Mn); bD = drag(m)
        nt = pressure_free(m) ? 2nd : 2nd + 4
        T = stretch === nothing ? Float64 : ComplexF64
        K = zeros(T, nt, nt); C = zeros(T, nt, nt); M = zeros(T, nt, nt)
        iu = 1:nd; iw = nd+1:2nd
        K[iu, iu] .= stretch === nothing ? real(P.Kd) : P.Kd
        C[iu, iu] .= bD .* Mb; C[iu, iw] .= -bD .* Mb; C[iw, iu] .= -bD .* Mb; C[iw, iw] .= bD .* Mb
        muu,muw,mwu,mww=inertia_blocks(m)
        M[iu, iu] .= muu .* Mb; M[iw, iw] .= mww .* Mb
        M[iu, iw] .= muw .* Mb; M[iw, iu] .= mwu .* Mb
        if !pressure_free(m)
            ip = 2nd+1:2nd+4
            K[iu, ip] .= -ps .* transpose(P.Bu); K[iw, ip] .= -ps .* transpose(P.Bw)
            K[ip, iu] .= -ps .* P.Bu; K[ip, iw] .= -ps .* P.Bw
            K[ip, ip] .= -(ps^2 * m.invM) .* P.Cpp
        end
        return K, C, M
    end
    error("unknown material $(typeof(m))")
end

"Frequency-domain element matrix S = K - i w C - w^2 M (complex symmetric)."
function element_matrix(X::AbstractMatrix, m, omega; stretch=nothing, nq=3, ps=1.0)
    if m isa Biot || m isa EQBiot
        return biot_matrix(X, m, omega; stretch=stretch, nq=nq, ps=ps, shp=autoshp(X))
    elseif m isa Elastic || m isa ViscoElastic
        return elastic_matrix(X, m, omega; stretch=stretch, nq=nq, shp=autoshp(X))
    end
    K, C, M = element_KCM(X, m; ps=ps, nq=nq, stretch=stretch)
    K .- (im * omega) .* C .- omega^2 .* M
end

"Fields at (xi, eta) of an equal-order UWQ8 element (p pointwise from the constitutive law, as the UEL)."
function uwq8_point(X::AbstractMatrix, m::UWQ8, ue::AbstractVector, xi, eta)
    b = m.b
    N, dN = shape_q8(xi, eta)
    _, dNdx = jacobian(X, dN)
    U = zeros(ComplexF64, 2); W = zeros(ComplexF64, 2); gU = zeros(ComplexF64, 2, 2); divW = 0.0im
    for k in 1:8
        ux, uy = ue[2k-1], ue[2k]; wx, wy = ue[16+2k-1], ue[16+2k]
        U[1] += N[k] * ux; U[2] += N[k] * uy; W[1] += N[k] * wx; W[2] += N[k] * wy
        gU[1, 1] += dNdx[1, k] * ux; gU[1, 2] += dNdx[2, k] * ux
        gU[2, 1] += dNdx[1, k] * uy; gU[2, 2] += dNdx[2, k] * uy
        divW += dNdx[1, k] * wx + dNdx[2, k] * wy
    end
    Q = 1 / b.invM
    dv = gU[1, 1] + gU[2, 2]
    p = -Q * ((b.alpha - b.n) * dv + b.n * divW)
    lam, G = lame(b), b.G
    s2 = (lam * dv + 2G * gU[1, 1], lam * dv + 2G * gU[2, 2], G * (gU[1, 2] + gU[2, 1]))
    st = (s2[1] - b.alpha * p, s2[2] - b.alpha * p, s2[3])
    x = sum(N[k] * X[1, k] for k in 1:8); y = sum(N[k] * X[2, k] for k in 1:8)
    (; x, y, U, W, gU, divW, p, s2, st)
end

"Gauss points of the 2x2 and 3x3 rules in the UWBASE order (3x3: k = 3(i-1)+j, xi from i, eta from j)."
gauss_points(n::Int) = (g = gauss1d(n)[1]; [(g[i], g[j]) for i in 1:n for j in 1:n])

"Convert a Q9 mesh to the Q8 (serendipity) mesh of the Abaqus decks: drop centre nodes, compact numbering."
function q8mesh(m::Mesh)
    size(m.E, 1) == 8 && return m
    E8 = m.E[1:8, :]
    used = falses(size(m.X, 2)); used[vec(E8)] .= true
    newid = zeros(Int, size(m.X, 2)); c = 0
    for k in eachindex(used)
        used[k] && (newid[k] = (c += 1))
    end
    X = m.X[:, used]
    E = map(k -> newid[k], E8)
    sets = Dict{Symbol,Vector{Int}}()
    for (s, v) in m.sets
        sets[s] = [newid[k] for k in v if newid[k] > 0]
    end
    info = copy(m.info); info[:q8] = true; info[:q9_to_q8] = newid
    Mesh(X, E, copy(m.mat), copy(m.region), sets, info)
end

"Assemble real sparse K, C, M (raw dofs). PML stretching is not allowed (time domain)."
function assemble_KCM(mesh::Mesh, dm::DofMap, mats; ps=1.0, nq=3)
    all(relative_inertia,mats) || throw(ArgumentError("up is supported only by the mixed frequency-domain solver"))
    I_ = Int[]; J_ = Int[]; VK = Float64[]; VC = Float64[]; VM = Float64[]
    for e in axes(mesh.E, 2)
        mesh.region[e] === :pml && error("assemble_KCM: PML elements cannot be used in the time domain")
        nodes = view(mesh.E, :, e)
        m = mats[mesh.mat[e]]
        K, C, M = element_KCM(mesh.X[:, nodes], m; ps=ps, nq=nq)
        d = elemdofs(dm, nodes, m)
        @inbounds for j in eachindex(d), i in eachindex(d)
            push!(I_, d[i]); push!(J_, d[j]); push!(VK, K[i, j]); push!(VC, C[i, j]); push!(VM, M[i, j])
        end
    end
    n = dm.n
    sparse(I_, J_, VK, n, n), sparse(I_, J_, VC, n, n), sparse(I_, J_, VM, n, n)
end

"""
Weak (consistent-flux) sealed-wall constraint of the Abaqus campaign (uel_dynamic/curved_sealed_wall.py):
int N_i n.(W - U) ds = 0 for every wall node i on the quadratic wall edges (3-point Gauss on each edge);
the dominant (radial) fluid component of each node is eliminated:
  W_dep,i = U_dep,i - sum_j B_ij (W_ind,j - U_ind,j).
Wall node order: closed loop, alternating corner / midside, starting at a corner (tunnel_mesh / polar_mesh).
"""
function weak_sealed_wall!(c::Constraints, mesh::Mesh, dm::DofMap; set=:wall, center=nothing, tol=1e-12)
    wall = mesh.sets[set]; cnt = length(wall); @assert iseven(cnt)
    xc, yc = center === nothing ? (0.0, mesh.info[:yc]) : center
    xy = mesh.X[:, wall]
    A = zeros(cnt, 2cnt)
    gx, gw = gauss1d(3)
    for e in 0:cnt÷2-1
        pick = [2e + 1, mod(2e + 2, cnt) + 1, 2e + 2]        # corner, next corner, midside (1-based)
        P = xy[:, pick]
        for (s, w) in zip(gx, gw)
            N = (s * (s - 1) / 2, s * (s + 1) / 2, 1 - s^2)
            d = (s - 0.5, s + 0.5, -2s)
            tx = sum(d[k] * P[1, k] for k in 1:3); ty = sum(d[k] * P[2, k] for k in 1:3)
            nds = (-ty, tx)
            for (ii, i) in enumerate(pick), (jj, j) in enumerate(pick)
                A[i, 2j-1] += w * N[ii] * N[jj] * nds[1]
                A[i, 2j] += w * N[ii] * N[jj] * nds[2]
            end
        end
    end
    dom = [abs(xy[2, i] - yc) > abs(xy[1, i] - xc) ? 2 : 1 for i in 1:cnt]   # dependent component (1 = x, 2 = y)
    dep = [2(i - 1) + dom[i] for i in 1:cnt]; ind = [2(i - 1) + 3 - dom[i] for i in 1:cnt]
    B = A[:, dep] \ A[:, ind]
    for i in 1:cnt
        k = wall[i]
        terms = Tuple{Int,Float64}[(dm.U[dom[i], k], 1.0)]
        for j in 1:cnt
            abs(B[i, j]) <= tol && continue
            kj = wall[j]; cj = 3 - dom[j]
            push!(terms, (dm.W[cj, kj], -B[i, j])); push!(terms, (dm.U[cj, kj], B[i, j]))
        end
        mpc!(c, dm.W[dom[i], k], terms)
    end
    (; A, B, cond=cond(A[:, dep]))
end
