# Postprocessing: wall fields, liner resultants, point evaluation, families.
#
# Families (TUSTRevised conventions). The incident wave is normalized so that its complex
# amplitude reproduces TUST's A-normalized field: drained U_x = A X(y) cos(phi) -> complex U_x(0,0) = A q^2/2;
# ideal undrained U_x = A X_u(y) sin(phi) -> U_x(0,0) = -i A (2 - q^2 - 2b)/2, phi = k x - w t.
# With phi0 = -w t, TUST writes R = sin(phi0) R^(s) + cos(phi0) R^(c); the FE quantity is Re[R^ e^{-i w t}],
# hence R^(c) = Re R^ and R^(s) = -Im R^.  Normal-stress terms: drained (s), undrained (c);
# shear-stress terms: drained (c), undrained (s).

function local_solution(dm::DofMap, mesh::Mesh, x::Vector{ComplexF64}, e::Int, m)
    x[elemdofs(dm, view(mesh.E, :, e), m)]
end

point_fields(Xe, m::Biot, ue, xi, eta; ps=1.0) = biot_point(Xe, m, ue, xi, eta; ps=ps)
point_fields(Xe, m::EQBiot, ue, xi, eta; ps=1.0) = biot_point(Xe, m, ue, xi, eta; ps=ps)
point_fields(Xe, m::Elastic, ue, xi, eta; ps=1.0) = elastic_point(Xe, m, ue, xi, eta)
point_fields(Xe, m::UWQ8, ue, xi, eta; ps=1.0) = uwq8_point(Xe, m, ue, xi, eta)
point_fields(Xe, m::ElasticQ8R, ue, xi, eta; ps=1.0) = elastic_point(Xe, m.e, ue, xi, eta)

"Rotate stress (xx,yy,xy) and vectors to polar components at angle th."
function polar(s, th)
    c, si = cos(th), sin(th)
    srr = s[1] * c^2 + s[2] * si^2 + 2s[3] * si * c
    stt = s[1] * si^2 + s[2] * c^2 - 2s[3] * si * c
    srt = (s[2] - s[1]) * si * c + s[3] * (c^2 - si^2)
    (srr, stt, srt)
end
polarvec(U, th) = (U[1] * cos(th) + U[2] * sin(th), -U[1] * sin(th) + U[2] * cos(th))

"Fields on the cavity wall (soil side) at the wall nodes, averaged between the two adjacent elements.
Returns vectors over the ordered wall nodes: theta, ur, ut, wr_minus_ur, p, srr, stt (total), srt,
stt_eff (Biot effective s''_tt), stt_terz (s_tt + p)."
function wall_fields(mesh::Mesh, dm::DofMap, mats, x; ps=1.0, set=:wall, gradp=nothing, omega=nothing)
    wall = mesh.sets[set]
    pos = Dict(k => i for (i, k) in enumerate(wall))
    nw = length(wall)
    acc = [zeros(ComplexF64, 13) for _ in 1:nw]; cnt = zeros(Int, nw)
    yc = mesh.info[:yc]
    wall_accumulate!(acc, cnt, pos, mesh, dm, mats[1], x, ps, yc, gradp, omega)   # function barrier: mats is untyped
    all(>(0), cnt) || throw(ArgumentError("wall_fields: wall nodes without owning soil-edge observations; refusing fabricated zero fields"))
    V = [a ./ c for (a, c) in zip(acc, cnt)]
    th = [atan(mesh.X[2, k] - yc, mesh.X[1, k]) for k in wall]
    g(i) = [v[i] for v in V]
    (; theta=th, ur=g(1), ut=g(2), wr_minus_ur=g(3), p=g(4), srr=g(5), stt=g(6), srt=g(7), stt_eff=g(8),
       stt_terz=g(9), ux=g(10), uy=g(11), wr_rec_minus_ur=g(12), count=cnt)
end

function wall_accumulate!(acc, cnt, pos, mesh::Mesh, dm::DofMap, m, x, ps, yc, gradp, omega)
    for e in axes(mesh.E, 2)
        mesh.mat[e] == 1 || continue
        nodes = mesh.E[:, e]
        (haskey(pos, nodes[1]) && haskey(pos, nodes[8]) && haskey(pos, nodes[4])) || continue
        ue = local_solution(dm, mesh, x, e, m)
        Xe = mesh.X[:, nodes]
        for (ln, eta) in ((1, -1.0), (8, 0.0), (4, 1.0))
            f = point_fields(Xe, m, ue, -1.0, eta; ps=ps)
            th = atan(f.y - yc, f.x)
            ur, ut = polarvec(f.U, th); wr, _ = polarvec(f.W, th)
            srr, stt, srt = polar(f.st, th)
            _, s2tt, _ = polar(f.s2, th)
            i = pos[nodes[ln]]
            wrr = 0.0im     # recovered relative normal flow (W_rec - U).e_r, if a recovered pressure gradient is given
            if gradp !== nothing && m isa Biot && !pressure_free(m)
                Wr = recovered_W(m, omega, f.U, gradp_at(mesh, gradp, e, -1.0, eta))
                wrr = polarvec(Wr, th)[1] - ur
            end
            vals = (ur, ut, wr - ur, f.p, srr, stt, srt, s2tt, stt + f.p, f.U[1], f.U[2], wrr, 0)
            a = acc[i]
            for j in 1:13
                a[j] += ComplexF64(vals[j])     # same promotion as the original vector literal
            end
            cnt[i] += 1
        end
    end
    acc
end

"""
    recover_gradp(mesh, dm, mats, x; ps=1.0) -> gp (2 x Nn, complex)

Superconvergent patch recovery (Zienkiewicz-Zhu) of the Q1 pressure gradient of the soil elements: the gradient is sampled
at the element centroids (the superconvergent points of bilinear elements); for every corner node with at least three such
elements a linear polynomial is fitted by least squares over its patch; every node of the patch elements receives the
polynomial value, averaged over the patches that cover it. Nodes not covered by any patch (one-element-wide meshes) take
the area-weighted average of the centroid gradients of their elements. O(h^2) in L2 (G2: rate 2.0 on the distorted mesh).
"""
function recover_gradp(mesh::Mesh, dm::DofMap, mats, x; ps=1.0)
    Nn = size(mesh.X, 2); ne = size(mesh.E, 2)
    xc = zeros(ne); yc = zeros(ne); gc = zeros(ComplexF64, 2, ne); area = zeros(ne); isp = falses(ne)
    corner_el = [Int[] for _ in 1:Nn]; any_el = [Int[] for _ in 1:Nn]
    for e in 1:ne
        m = mats[mesh.mat[e]]
        (isbiot(m) && haspdofs(m)) || continue
        isp[e] = true
        nodes = mesh.E[:, e]; Xe = mesh.X[:, nodes]; nn = length(nodes); shp = autoshp(Xe)
        N, dN = shape(shp, 0.0, 0.0)
        detJ, _ = jacobian(Xe, dN)
        J = [sum(dN[1, k] * Xe[1, k] for k in 1:nn) sum(dN[1, k] * Xe[2, k] for k in 1:nn);
             sum(dN[2, k] * Xe[1, k] for k in 1:nn) sum(dN[2, k] * Xe[2, k] for k in 1:nn)]
        pn = ps .* x[[dm.P[k] for k in nodes[1:4]]]
        g1 = [0.25 * REF_XI[i] for i in 1:4]; g2 = [0.25 * REF_ETA[i] for i in 1:4]      # Q1 derivatives at the centre
        gp = J \ [sum(g1 .* pn), sum(g2 .* pn)]
        xc[e] = sum(N[k] * Xe[1, k] for k in 1:nn); yc[e] = sum(N[k] * Xe[2, k] for k in 1:nn)
        gc[:, e] .= gp; area[e] = 4detJ
        for k in nodes[1:4]; push!(corner_el[k], e); end
        for k in nodes; push!(any_el[k], e); end
    end
    acc = zeros(ComplexF64, 2, Nn); cnt = zeros(Int, Nn)
    for k in 1:Nn
        els = corner_el[k]; length(els) >= 3 || continue
        # least-squares fit g(x,y) = a + b (x - xk) + c (y - yk) over the centroid samples of the patch
        Amat = [ones(length(els)) (xc[els] .- mesh.X[1, k]) (yc[els] .- mesh.X[2, k])]
        cx = Amat \ gc[1, els]; cy = Amat \ gc[2, els]
        for e in els, j in mesh.E[:, e]
            dx = mesh.X[1, j] - mesh.X[1, k]; dy = mesh.X[2, j] - mesh.X[2, k]
            acc[1, j] += cx[1] + cx[2] * dx + cx[3] * dy; acc[2, j] += cy[1] + cy[2] * dx + cy[3] * dy
            cnt[j] += 1
        end
    end
    gp = zeros(ComplexF64, 2, Nn)
    for j in 1:Nn
        if cnt[j] > 0
            gp[:, j] .= acc[:, j] ./ cnt[j]
        elseif !isempty(any_el[j])                 # no patch covers this node: area-weighted centroid average
            els = any_el[j]; wsum = sum(area[els])
            gp[:, j] .= sum(area[e] .* gc[:, e] for e in els) ./ wsum
        end
    end
    gp
end

"Fluid displacement from the fluid momentum law with a (recovered) pressure gradient, independent of the discrete W:
W = [n grad p + (i w bD - w^2 msf) U - ff] / (w^2 mff + i w bD); ff = fluid body force (zero in the physical problem,
nonzero for manufactured solutions)."
function recovered_W(m::Biot, omega, U, gp; ff=nothing)
    b = drag(m, omega)
    _,_,mwu,mww=inertia_blocks(m)
    num = m.n .* gp .+ (im * omega * b - omega^2 * mwu) .* U
    ff === nothing || (num = num .- ff)
    num ./ (omega^2 * mww + im * omega * b)
end

"Recovered gradient at a local point of element e (nodal gp interpolated with the element shape functions)."
function gradp_at(mesh::Mesh, gp, e::Int, xi, eta)
    nodes = mesh.E[:, e]; N, _ = shape(autoshp(mesh.X[:, nodes]), xi, eta)
    [sum(N[k] * gp[1, nodes[k]] for k in eachindex(nodes)), sum(N[k] * gp[2, nodes[k]] for k in eachindex(nodes))]
end

"Diametral change Delta d(theta) = U_r(theta) + U_r(theta + pi) on the ordered wall nodes (uniform angles)."
function diametral(ur::AbstractVector)
    n = length(ur); @assert iseven(n)
    [ur[i] + ur[mod1(i + n ÷ 2, n)] for i in 1:n]
end

"""
Ring (liner) resultants through the thickness at every nodal angle: thrust N = int s_tt dr,
moment M = int s_tt (r - r_m) dr (positive = tension on the outer, soil-side fibre), shear V = int s_rt dr.
Radial Gauss integration (ngp points per element layer) along the straight nodal rays of the polar liner mesh.
Returns angles in [0, 2pi) (ascending) and complex amplitudes.
"""
function ring_resultants(mesh::Mesh, dm::DofMap, mats, x; mat=2, center=nothing, ngp=5)
    xc, yc = center === nothing ? (0.0, mesh.info[:yc]) : center
    check_polar_liner_map(mesh; mat, center=(xc, yc), strict=true)
    lnodes = unique(vec(mesh.E[:, mesh.mat.==mat]))
    rr = [hypot(mesh.X[1, k] - xc, mesh.X[2, k] - yc) for k in lnodes]
    rm = (minimum(rr) + maximum(rr)) / 2
    xg, wg = gauss1d(ngp)
    acc = Dict{Tuple{Int,Int},Vector{ComplexF64}}()
    twopi = round(Int, 2pi * 1e6)
    for e in axes(mesh.E, 2)
        mesh.mat[e] == mat || continue
        nodes = mesh.E[:, e]; Xe = mesh.X[:, nodes]; m = mats[mat]
        ue = local_solution(dm, mesh, x, e, m)
        nn = size(Xe, 2); shp = autoshp(Xe)
        N0, _ = shape(shp, 0.0, 0.0)
        xe0 = sum(N0[k] * Xe[1, k] for k in 1:nn); ye0 = sum(N0[k] * Xe[2, k] for k in 1:nn)
        lk = round(Int, hypot(xe0 - xc, ye0 - yc) * 1e6)
        # resultants at the circumferential Barlow points eta = -+1/sqrt(3) (optimal stress points of the
        # quadratic element), each with its own angle; linear extrapolation to the nodal angles eta = -1, 0, 1
        gb = (-1 / sqrt(3), 1 / sqrt(3))
        vb = [zeros(ComplexF64, 3) for _ in 1:2]
        r9 = hypot(xe0 - xc, ye0 - yc)
        for (ib, eta) in enumerate(gb)
            Np, _ = shape(shp, 0.0, eta)
            # isoparametric arc factor: off-node points lie at s(eta) times the true radius; integrate in rho = r/s
            sfac = hypot(sum(Np[k] * Xe[1, k] for k in 1:nn) - xc, sum(Np[k] * Xe[2, k] for k in 1:nn) - yc) / r9
            for (xi, w) in zip(xg, wg)
                f = point_fields(Xe, m, ue, xi, eta)
                _, dN = shape(shp, xi, eta)
                dr = hypot(sum(dN[1, k] * Xe[1, k] for k in 1:nn), sum(dN[1, k] * Xe[2, k] for k in 1:nn)) * w / sfac
                r = hypot(f.x - xc, f.y - yc) / sfac
                thp = atan(f.y - yc, f.x - xc)
                _, stt, srt = polar(f.st, thp)
                vb[ib][1] += stt * dr; vb[ib][2] += stt * (r - rm) * dr; vb[ib][3] += srt * dr
            end
        end
        for (eta, ln) in ((-1.0, 1), (0.0, 8), (1.0, 4))
            th = mod(atan(Xe[2, ln] - yc, Xe[1, ln] - xc), 2pi)
            ak = round(Int, th * 1e6); ak == twopi && (ak = 0)
            v = get!(acc, (ak, lk), zeros(ComplexF64, 4))
            for c in 1:3
                v[c] += (vb[1][c] + vb[2][c]) / 2 + (vb[2][c] - vb[1][c]) / 2 * eta * sqrt(3)
            end
            v[4] += 1
        end
    end
    angs = sort(unique(first.(collect(keys(acc)))))
    N = zeros(ComplexF64, length(angs)); M = zeros(ComplexF64, length(angs)); V = zeros(ComplexF64, length(angs))
    for (i, a) in enumerate(angs)
        for ((ak, lk), v) in acc
            ak == a || continue
            N[i] += v[1] / v[4]; M[i] += v[2] / v[4]; V[i] += v[3] / v[4]
        end
    end
    (; theta=angs ./ 1e6, N, M, V, rm)
end
liner_forces(mesh::Mesh, dm::DofMap, mats, x; ngp=5) = ring_resultants(mesh, dm, mats, x; ngp=ngp)

"""
    check_polar_liner_map(mesh; mat=2, center=(0, mesh.info[:yc]), atol_theta=1e-6, rtol_r=1e-6, strict=false)

Structured polar-map contract assumed by `ring_resultants` (the circular liner-resultant observer), checked on
the elements of material `mat` about `center`:

1. radial element lines: the node pairs (1,2), (8,6), (4,3) joining the edges xi = -1 and xi = +1 share their
   polar angle (|dtheta| <= atol_theta), so the through-thickness integration runs along a nodal ray;
2. the observer's nodal angle keys (theta of nodes 1,8,4 rounded to 1e-6 rad) coincide across all liner layers
   (element-centre radius keys), so every reported angle sums the complete thickness.

`max_radius_spread` (relative radius spread of the nodes of the edges xi = -1 and xi = +1, e.g. chordal mid-side
nodes) is reported as a geometric diagnostic only; the observer's arc factor accounts for off-circle points.
Generated `tunnel_mesh`/`opening_mesh` liners satisfy the contract by construction; imported (Gmsh) circular
liners must be checked. Returns (; ok, max_angle_misalignment, max_radius_spread, layers, incomplete_angles);
with `strict=true` a violation throws an `ArgumentError`.
"""
function check_polar_liner_map(mesh::Mesh; mat=2, center=nothing, atol_theta=1e-6, strict=false)
    xc, yc = center === nothing ? (0.0, mesh.info[:yc]) : center
    twopi = round(Int, 2pi * 1e6)
    misalign = 0.0; spread = 0.0
    keys_by_angle = Dict{Int,Set{Int}}(); layers = Set{Int}()
    for e in axes(mesh.E, 2)
        mesh.mat[e] == mat || continue
        Xe = mesh.X[:, mesh.E[:, e]]
        nn = size(Xe, 2); shp = autoshp(Xe)
        th(k) = atan(Xe[2, k] - yc, Xe[1, k] - xc)
        rr(k) = hypot(Xe[1, k] - xc, Xe[2, k] - yc)
        for (a, b) in ((1, 2), (8, 6), (4, 3))
            misalign = max(misalign, abs(rem2pi(th(a) - th(b), RoundNearest)))
        end
        for edge in ((1, 8, 4), (2, 6, 3))
            r = rr.(edge); spread = max(spread, (maximum(r) - minimum(r)) / max(maximum(r), floatmin(Float64)))
        end
        N0, _ = shape(shp, 0.0, 0.0)
        xe0 = sum(N0[k] * Xe[1, k] for k in 1:nn); ye0 = sum(N0[k] * Xe[2, k] for k in 1:nn)
        lk = round(Int, hypot(xe0 - xc, ye0 - yc) * 1e6); push!(layers, lk)
        for ln in (1, 8, 4)
            ak = round(Int, mod(th(ln), 2pi) * 1e6); ak == twopi && (ak = 0)
            push!(get!(keys_by_angle, ak, Set{Int}()), lk)
        end
    end
    incomplete = count(v -> v != layers, values(keys_by_angle))
    ok = !isempty(layers) && misalign <= atol_theta && incomplete == 0
    out = (; ok, max_angle_misalignment=misalign, max_radius_spread=spread, layers=length(layers), incomplete_angles=incomplete)
    strict && !ok && throw(ArgumentError("Liner mesh (material $mat) violates the structured polar-map contract of the ring-resultant observer " *
        "(max angle misalignment $(misalign) rad, angles missing layers $(incomplete) of $(length(keys_by_angle))); " *
        "the circular liner observer requires radial element lines and ring-aligned layers. Use a structured polar liner mesh."))
    out
end

"Locate (x,y): returns (e, xi, eta) or nothing. Newton inversion of the Q9 map inside bounding boxes."
function locate(mesh::Mesh, x, y; elements=axes(mesh.E, 2))
    for e in elements
        loc = locate_in(mesh, e, x, y)
        loc === nothing || return loc
    end
    nothing
end

"Bounding-box test and Newton inversion of one element: (e, xi, eta) or nothing."
function locate_in(mesh::Mesh, e, x, y)
    Xe = mesh.X[:, mesh.E[:, e]]
    (minimum(Xe[1, :]) - 1e-9 <= x <= maximum(Xe[1, :]) + 1e-9 && minimum(Xe[2, :]) - 1e-9 <= y <= maximum(Xe[2, :]) + 1e-9) || return nothing
    xi = eta = 0.0
    nn = size(Xe, 2); shp = autoshp(Xe)
    for _ in 1:30
        N, dN = shape(shp, xi, eta)
        fx = sum(N[k] * Xe[1, k] for k in 1:nn) - x; fy = sum(N[k] * Xe[2, k] for k in 1:nn) - y
        J = [sum(dN[1, k] * Xe[1, k] for k in 1:nn) sum(dN[2, k] * Xe[1, k] for k in 1:nn);
             sum(dN[1, k] * Xe[2, k] for k in 1:nn) sum(dN[2, k] * Xe[2, k] for k in 1:nn)]
        d = J \ [fx, fy]
        xi -= d[1]; eta -= d[2]
        norm(d) < 1e-13 && break
    end
    (abs(xi) <= 1 + 1e-8 && abs(eta) <= 1 + 1e-8) ? (e, xi, eta) : nothing
end

"""
    PointLocator(mesh)

Uniform bucket grid over the tolerance-expanded element bounding boxes. `locate(L, x, y)` tests only the
elements of the point's bucket, in ascending element order, with the same test as `locate(mesh, x, y)`;
it therefore returns the same element and local coordinates as the linear scan over all elements.
"""
struct PointLocator
    mesh::Mesh
    x0::Float64; y0::Float64; hx::Float64; hy::Float64
    nx::Int; ny::Int
    start::Vector{Int}       # bucket b holds elems[start[b]:start[b+1]-1], ascending
    elems::Vector{Int}
    x1::Float64; y1::Float64
end
function PointLocator(mesh::Mesh)
    ne = size(mesh.E, 2)
    lo = zeros(2, ne); hi = zeros(2, ne)
    for e in 1:ne, r in 1:2
        v = view(mesh.X, r, view(mesh.E, :, e))
        lo[r, e] = minimum(v) - 1e-9; hi[r, e] = maximum(v) + 1e-9
    end
    x0, y0 = minimum(view(lo, 1, :); init=0.0), minimum(view(lo, 2, :); init=0.0)
    x1, y1 = maximum(view(hi, 1, :); init=0.0), maximum(view(hi, 2, :); init=0.0)
    nb = max(1, round(Int, sqrt(ne)))
    nx = ny = nb
    hx = max(x1 - x0, floatmin()) / nx; hy = max(y1 - y0, floatmin()) / ny
    cell(v, v0, h, n) = clamp(floor(Int, (v - v0) / h) + 1, 1, n)
    buckets = [Int[] for _ in 1:nx*ny]
    for e in 1:ne      # ascending, so every bucket list is sorted
        for j in cell(lo[2, e], y0, hy, ny):cell(hi[2, e], y0, hy, ny), i in cell(lo[1, e], x0, hx, nx):cell(hi[1, e], x0, hx, nx)
            push!(buckets[(j-1)*nx+i], e)
        end
    end
    start = cumsum([1; length.(buckets)])
    elems = Vector{Int}(undef, start[end] - 1)     # linear-time flattening (reduce with init copies quadratically)
    for (b, list) in enumerate(buckets)
        copyto!(elems, start[b], list, 1, length(list))
    end
    PointLocator(mesh, x0, y0, hx, hy, nx, ny, start, elems, x1, y1)
end
function locate(L::PointLocator, x, y)
    (L.x0 <= x <= L.x1 && L.y0 <= y <= L.y1) || return nothing    # no bounding box contains the point (or NaN)
    i = clamp(floor(Int, (x - L.x0) / L.hx) + 1, 1, L.nx); j = clamp(floor(Int, (y - L.y0) / L.hy) + 1, 1, L.ny)
    b = (j - 1) * L.nx + i
    for k in L.start[b]:L.start[b+1]-1
        loc = locate_in(L.mesh, L.elems[k], x, y)
        loc === nothing || return loc
    end
    nothing
end

"Evaluate fields at physical points."
function eval_points(mesh::Mesh, dm::DofMap, mats, x, pts; ps=1.0)
    L = PointLocator(mesh)
    map(pts) do (px, py)
        loc = locate(L, px, py)
        loc === nothing && return nothing
        e, xi, eta = loc
        m = mats[mesh.mat[e]]
        point_fields(mesh.X[:, mesh.E[:, e]], m, local_solution(dm, mesh, x, e, m), xi, eta; ps=ps)
    end
end

families(z) = (c=real.(z), s=-imag.(z))
"Normal-stress and shear-stress terms from complex amplitudes (see header)."
function normal_shear(z, mode::Symbol)
    f = families(z)
    mode === :drained ? (normal=f.s, shear=f.c) : (normal=f.c, shear=f.s)
end

"Fourier coefficients c_n of samples on uniform angles theta_j (exp(i n theta) basis)."
function fourier(vals::AbstractVector, theta::AbstractVector, nmax::Int)
    Dict(n => sum(vals[j] * cis(-n * theta[j]) for j in eachindex(vals)) / length(vals) for n in -nmax:nmax)
end
