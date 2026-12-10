# Lining forces and wall fields of openings of general shape, sampled at prescribed arc-length stations of the
# exact wall path (WallPath). The lining is a curved beam of uniform thickness tl normal to the wall; its section
# at wall arc length s is the straight segment along the LOCAL wall normal n(s) through the mid-surface point
# C(s) - (tl/2) n(s). N, M and V are integrated across the actual (quadratic) lining elements on that segment by
# `normal_liner_section` (exact quadratic element-edge crossings, Gauss quadrature on every piece, no stress
# extrapolation or nodal averaging). M is taken about the mid-surface, positive for tension on the outer
# (ground-side) fibre, as in `ring_resultants`. A section that coincides with an element edge is evaluated
# from both sides and the two one-sided values are averaged; both are kept.

"Elements whose node bounding box meets the segment mid +- window*n (prefilter only; ownership is exact)."
function section_candidates(mesh, elements, boxes, mid, n, window)
    p = mid .- window .* n; q = mid .+ window .* n
    lo = min.(p, q); hi = max.(p, q)
    [e for (e, b) in zip(elements, boxes) if b[1] <= hi[1] && b[3] >= lo[1] && b[2] <= hi[2] && b[4] >= lo[2]]
end
function element_boxes(mesh, elements; pad=0.0)
    [(minimum(mesh.X[1, mesh.E[:, e]]) - pad, minimum(mesh.X[2, mesh.E[:, e]]) - pad,
      maximum(mesh.X[1, mesh.E[:, e]]) + pad, maximum(mesh.X[2, mesh.E[:, e]]) + pad) for e in elements]
end

"""
    curved_beam_sections(mesh, dm, mats, x; path, tl, elements, s, ngp=5) -> NamedTuple

Thrust N, moment M and shear V of a lining of thickness `tl` on the wall `path` at the wall arc-length stations
`s`, integrated through the thickness along the local wall normal (see the file header). Returns vectors over the
stations: s (wall arc length), s_mid (mid-surface arc length), x, y (mid-surface point), normal, kappa_mid,
N, M, V (averages of the two one-sided values) and N_sides, M_sides, V_sides (2-tuples), thickness (integrated
section length).
"""
function curved_beam_sections(mesh::Mesh, dm::DofMap, mats, x; path::WallPath, tl, elements, s, ngp=5)
    tl > 0 || throw(ArgumentError("Lining thickness must be positive"))
    es = collect(elements); isempty(es) && throw(ArgumentError("No lining elements"))
    boxes = element_boxes(mesh, es; pad=1e-9 * path.L)
    window = 0.75tl
    n_st = length(s)
    out = (; s=Float64[], s_mid=Float64[], x=Float64[], y=Float64[], normal=NTuple{2,Float64}[], kappa_mid=Float64[],
        N=ComplexF64[], M=ComplexF64[], V=ComplexF64[], N_sides=NTuple{2,ComplexF64}[], M_sides=NTuple{2,ComplexF64}[],
        V_sides=NTuple{2,ComplexF64}[], thickness=Float64[], inner_offset=Float64[], outer_offset=Float64[])
    for si in s
        w = path_eval(path, si; d=-tl / 2)
        cand = section_candidates(mesh, es, boxes, w.x, w.n, window)
        sec = [normal_liner_section(mesh, dm, mats, x, w.x, w.n; elements=cand, window, ngp, trace_side=side) for side in (-1, 1)]
        push!(out.s, mod(si, path.L)); push!(out.s_mid, offset_arclength(path, si; d=-tl / 2))
        push!(out.x, w.x[1]); push!(out.y, w.x[2]); push!(out.normal, (w.n[1], w.n[2])); push!(out.kappa_mid, w.kappa)
        push!(out.N, (sec[1].N + sec[2].N) / 2); push!(out.M, (sec[1].M + sec[2].M) / 2); push!(out.V, (sec[1].V + sec[2].V) / 2)
        push!(out.N_sides, (sec[1].N, sec[2].N)); push!(out.M_sides, (sec[1].M, sec[2].M)); push!(out.V_sides, (sec[1].V, sec[2].V))
        push!(out.thickness, (sec[1].thickness + sec[2].thickness) / 2)
        push!(out.inner_offset, (sec[1].inner_offset + sec[2].inner_offset) / 2); push!(out.outer_offset, (sec[1].outer_offset + sec[2].outer_offset) / 2)
    end
    merge(out, (; tl, scope="Curved-beam section resultants along the local wall normal at prescribed wall arc-length stations; M about the mid-surface, positive for outer (ground-side) fibre tension; one-sided values at element edges averaged"))
end

"""
    curved_beam_barlow(mesh, dm, mats, x; path, tl, elements, outer_set, s, ngp=5) -> NamedTuple

Curved-beam N, M, V recovered from the tangential Barlow points of the lining elements: for every lining column
(the elements whose ground-side edge lies on `outer_set`), sections along the local wall normal are integrated
at the two points of that edge with edge coordinate z = -+1/sqrt(3) (the optimal stress points of the quadratic
element in the tangential direction), and the resultants are interpolated linearly in arc length inside the
column; at a column boundary the two adjacent extrapolations are averaged (the recovery of `ring_resultants`,
here for any wall shape). Same station convention and outputs as `curved_beam_sections`.
"""
function curved_beam_barlow(mesh::Mesh, dm::DofMap, mats, x; path::WallPath, tl, elements, outer_set::Symbol, s, ngp=5)
    L = path.L; rel(v, a) = mod(v - a + L / 2, L) - L / 2
    edges = edge_elements(mesh, outer_set; mat=2); isempty(edges) && throw(ArgumentError("No lining edges on $outer_set"))
    cols = NamedTuple[]
    for (e, i) in edges
        a, b, m = edge_nodes(mesh, e, i)
        pt(z) = (N = (z * (z - 1) / 2, 1 - z^2, z * (z + 1) / 2); N[1] .* mesh.X[:, a] .+ N[2] .* mesh.X[:, m] .+ N[3] .* mesh.X[:, b])
        sa = path_project(path, mesh.X[:, a]).s; sb = path_project(path, mesh.X[:, b]).s
        sm, sp = path_project(path, pt(-1 / sqrt(3))).s, path_project(path, pt(1 / sqrt(3))).s
        rel(sb, sa) < 0 && ((sa, sb) = (sb, sa); (sm, sp) = (sp, sm))
        push!(cols, (; sa, sb, sm, sp))
    end
    # one column per distinct tangential interval (all lining layers are crossed by each section)
    uniq = NamedTuple[]
    for c in sort(cols; by=c -> c.sa)
        (isempty(uniq) || abs(rel(c.sa, uniq[end].sa)) > 1e-9 * L) && push!(uniq, c)
    end
    bs = curved_beam_sections(mesh, dm, mats, x; path, tl, elements, s=vcat([c.sm for c in uniq], [c.sp for c in uniq]), ngp)
    n = length(uniq)
    val(q, k, si) = (c = uniq[k]; vm = getproperty(bs, q)[k]; vp = getproperty(bs, q)[n+k]; d = rel(c.sp, c.sm);
        vm + (vp - vm) * rel(si, c.sm) / d)
    out = (; s=Float64[], N=ComplexF64[], M=ComplexF64[], V=ComplexF64[])
    for si in s
        owners = [k for (k, c) in enumerate(uniq) if -1e-9 * L <= rel(si, c.sa) <= rel(c.sb, c.sa) + 1e-9 * L]
        isempty(owners) && throw(ArgumentError("Station $si not covered by the lining columns"))
        push!(out.s, mod(si, L))
        for q in (:N, :M, :V)
            push!(getproperty(out, q), sum(val(q, k, si) for k in owners) / length(owners))
        end
    end
    merge(out, (; columns=n, scope="Tangential Barlow-point recovery of curved-beam sections along the local wall normal; linear in arc length within a lining column, averaged at column boundaries"))
end

"""
    wall_interpolate(path, sb, vals, s; npts=4) -> Vector

Piecewise Lagrange interpolation (degree npts - 1) in wall arc length of samples `vals` taken at the stations
`sb`, evaluated at the stations `s`. The wall is split at its curvature jumps (`path.joins`): a stencil never
crosses a jump (the lining forces and the wall stresses are continuous there but their arc-length derivatives
jump), so near a jump the stencil is one-sided; at a station on a jump the two one-sided values are averaged.
A wall without jumps is one periodic piece. The stencil is the npts samples of the piece nearest the station.
"""
function wall_interpolate(path::WallPath, sb, vals, s; npts=4)
    L = path.L; tol = 1e-9 * L; rel(v, a) = mod(v - a + L / 2, L) - L / 2
    length(sb) == length(vals) || throw(ArgumentError("Stations and values differ in length"))
    J = Float64[]
    for v in sort!([mod(j.s, L) for j in path.joins])      # a jump at s = L (rounding) is the jump at s = 0
        (isempty(J) || v - J[end] > tol) && push!(J, v)
    end
    length(J) > 1 && L - J[end] + J[1] <= tol && pop!(J)
    lag(u, uk, vk) = sum(vk[i] * prod((u - uk[j]) / (uk[i] - uk[j]) for j in eachindex(uk) if j != i; init=1.0) for i in eachindex(uk))
    pick(u, us) = (o = sortperm(abs.(us .- u)); o[1:min(npts, length(o))])
    out = Vector{eltype(vals)}(undef, length(s))
    if isempty(J)
        for (k, t) in enumerate(s)
            us = [rel(v, t) for v in sb]; o = pick(0.0, us)
            out[k] = lag(0.0, us[o], vals[o])
        end
        return out
    end
    lens = [mod(J[mod1(k + 1, end)] - J[k], L) for k in eachindex(J)]; length(J) == 1 && (lens[1] = L)
    member = [Int[] for _ in J]; upos = [Float64[] for _ in J]
    for (i, v) in enumerate(sb)
        k = findfirst(q -> mod(v - J[q], L) < lens[q], eachindex(J))
        k === nothing && throw(ArgumentError("Sample station $v not on the wall"))
        push!(member[k], i); push!(upos[k], mod(v - J[k], L))
    end
    for (k, t) in enumerate(s)
        acc = zero(eltype(vals)); n = 0
        for q in eachindex(J)
            u = mod(t - J[q] + tol, L) - tol
            -tol <= u <= lens[q] + tol || continue
            length(member[q]) >= 2 || throw(ArgumentError("Fewer than two samples between the curvature jumps at s = $(J[q])"))
            o = pick(u, upos[q]); acc += lag(u, upos[q][o], vals[member[q][o]]); n += 1
        end
        n > 0 || throw(ArgumentError("Station $t not covered"))
        out[k] = acc / n
    end
    out
end

"Tangential Barlow stations (edge coordinate -+1/sqrt(3)) of the quadratic edges of `set` (material `mat`), projected on `path`."
function barlow_stations(mesh::Mesh, set::Symbol, path::WallPath; mat)
    edges = edge_elements(mesh, set; mat); isempty(edges) && throw(ArgumentError("No edges of material $mat on $set"))
    sb = Float64[]; spans = NTuple{2,Float64}[]
    for (e, i) in edges
        a, b, m = edge_nodes(mesh, e, i)
        pt(z) = (N = (z * (z - 1) / 2, 1 - z^2, z * (z + 1) / 2); N[1] .* mesh.X[:, a] .+ N[2] .* mesh.X[:, m] .+ N[3] .* mesh.X[:, b])
        push!(sb, path_project(path, pt(-1 / sqrt(3))).s, path_project(path, pt(1 / sqrt(3))).s)
        push!(spans, (path_project(path, mesh.X[:, a]).s, path_project(path, mesh.X[:, b]).s))
    end
    L = path.L; rel(v, a) = mod(v - a + L / 2, L) - L / 2
    inside(sp, j) = (d = rel(sp[2], sp[1]); u = sign(d) * rel(j.s, sp[1]); 1e-9L < u < abs(d) - 1e-9L)
    straddle = count(sp -> any(j -> inside(sp, j), path.joins), spans)
    (; s=sb, edges=length(edges), straddling_edges=straddle)
end

"""
    curved_beam_recovered(mesh, dm, mats, x; path, tl, elements, outer_set, s, ngp=2, npts=4) -> NamedTuple

Default lining-force observer for general walls. Thrust N, moment M and shear V are evaluated on sections along
the local wall normal (`curved_beam_sections`) at the tangential Barlow stations of every lining column (the
projections of the points z = -+1/sqrt(3) of the ground-side lining edges on `outer_set`), integrated through the
thickness with `ngp`-point Gauss-Legendre rules on every crossed element (ngp = 2: the 2 x 2 Gauss points of the
Q9 lining elements, the points where both stress directions are superconvergent; exact for the polynomial
through-thickness stress of the element). Between the Barlow stations the resultants are interpolated by
`wall_interpolate` (degree npts - 1, never across a curvature jump). The direct sections at the stations s
(`curved_beam_sections`, element-edge and mid-node samples) are kept as a diagnostic by the callers.
Outputs as `curved_beam_sections` (s, s_mid, x, y, normal, kappa_mid, N, M, V) plus the Barlow samples.
"""
function curved_beam_recovered(mesh::Mesh, dm::DofMap, mats, x; path::WallPath, tl, elements, outer_set::Symbol, s, ngp=2, npts=4)
    bst = barlow_stations(mesh, outer_set, path; mat=2)
    bs = curved_beam_sections(mesh, dm, mats, x; path, tl, elements, s=bst.s, ngp)
    thick = maximum(abs.(bs.thickness .- tl)) / tl
    # a missing element layer would show as >= 1/Nl; the tolerance admits the quadratic approximation of curved walls
    thick < 1e-3 || throw(ArgumentError("Barlow sections do not cross the full lining thickness (relative deviation $thick)"))
    N = wall_interpolate(path, bs.s, bs.N, s; npts); M = wall_interpolate(path, bs.s, bs.M, s; npts); V = wall_interpolate(path, bs.s, bs.V, s; npts)
    ws = [path_eval(path, si; d=-tl / 2) for si in s]
    (; s=[mod(si, path.L) for si in s], s_mid=[offset_arclength(path, si; d=-tl / 2) for si in s], x=[w.x[1] for w in ws], y=[w.x[2] for w in ws],
       normal=[(w.n[1], w.n[2]) for w in ws], kappa_mid=[w.kappa for w in ws], N, M, V,
       barlow=(; s=bs.s, N=bs.N, M=bs.M, V=bs.V, thickness=bs.thickness), thickness_deviation=thick, columns=bst.edges, straddling_columns=bst.straddling_edges,
       tl, ngp, npts, scope="Barlow-point curved-beam sections along the local wall normal (ngp-point Gauss-Legendre through every lining element), interpolated in arc length between curvature jumps (degree npts - 1)")
end

"""
    boundary_recovered(mesh, dm, mats, x; set, mat, path, s, ps=1.0, npts=4) -> NamedTuple

Wall stresses of material `mat` on the edges of `set` sampled at the tangential Barlow points of every edge
(`boundary_samples` at those stations, one owning edge each) and interpolated in arc length by `wall_interpolate`.
Returns s, hoop, normal_stress, shear (recovered) and the samples. The pore pressure, a continuous nodal field,
is reported by `boundary_samples` directly.
"""
function boundary_recovered(mesh::Mesh, dm::DofMap, mats, x; set::Symbol, mat::Int, path::WallPath, s, ps=1.0, npts=4)
    bst = barlow_stations(mesh, set, path; mat)
    b = boundary_samples(mesh, dm, mats, x; set, mat, path, s=bst.s, ps)
    maximum(b.count) == 1 || throw(ArgumentError("A Barlow station of $set is owned by more than one edge"))
    (; s=[mod(si, path.L) for si in s], hoop=wall_interpolate(path, b.s, b.hoop, s; npts), normal_stress=wall_interpolate(path, b.s, b.normal_stress, s; npts),
       shear=wall_interpolate(path, b.s, b.shear, s; npts), samples=b, straddling_edges=bst.straddling_edges, npts)
end

"Wall arc-length stations of the nodes of a boundary set (sorted, unique to 1e-12 L)."
function set_stations(mesh::Mesh, set::Symbol, path::WallPath)
    s = sort([path_project(path, mesh.X[:, k]).s for k in mesh.sets[set]])
    out = Float64[]
    for v in s
        (isempty(out) || v - out[end] > 1e-12 * path.L) && push!(out, v)
    end
    length(out) > 1 && path.L - out[end] + out[1] <= 1e-12 * path.L && pop!(out)
    out
end

"""
    boundary_samples(mesh, dm, mats, x; set, mat, path, s, ps=1.0) -> NamedTuple

Fields of material `mat` sampled on the quadratic boundary edges of `set` at the wall arc-length stations `s`
(stations are located by projecting the edge onto the exact path, bisection in the edge coordinate). Stresses are
one-sided element values; at an edge end the values of the two adjacent edges are averaged. Tangential (hoop)
normal stress uses the exact path tangent. Returns s, x, y, hoop (total), normal_stress, shear, p (Biot only,
else 0), U (2-vectors).
"""
function boundary_samples(mesh::Mesh, dm::DofMap, mats, x; set::Symbol, mat::Int, path::WallPath, s, ps=1.0)
    edges = edge_elements(mesh, set; mat)
    isempty(edges) && throw(ArgumentError("No edges of material $mat on set $set"))
    L = path.L
    proj(e, i, z) = begin
        a, b, m = edge_nodes(mesh, e, i); N = (z * (z - 1) / 2, 1 - z^2, z * (z + 1) / 2)
        X = N[1] .* mesh.X[:, a] .+ N[2] .* mesh.X[:, m] .+ N[3] .* mesh.X[:, b]
        path_project(path, X).s
    end
    spans = [(e, i, proj(e, i, -1.0), proj(e, i, 1.0)) for (e, i) in edges]
    rel(v, a) = mod(v - a + L / 2, L) - L / 2                     # signed periodic difference v - a
    res = (; s=Float64[], x=Float64[], y=Float64[], hoop=ComplexF64[], normal_stress=ComplexF64[], shear=ComplexF64[], p=ComplexF64[], U=Vector{ComplexF64}[], count=Int[])
    for target in s
        acc = zeros(ComplexF64, 6); xy = zeros(2); cnt = 0
        for (e, i, sa, sb) in spans
            lo, hi = sa, sb; dir = rel(hi, lo) > 0 ? 1 : -1      # edge orientation along s
            len = abs(rel(hi, lo)); u = dir * rel(target, lo)
            -1e-12 * L <= u <= len + 1e-12 * L || continue
            # bisection in z for the projected station
            z0, z1 = -1.0, 1.0
            for _ in 1:60
                zm = (z0 + z1) / 2; dir * rel(proj(e, i, zm), lo) < u ? (z0 = zm) : (z1 = zm)
            end
            z = (z0 + z1) / 2
            xi, eta = i == 1 ? (z, -1.0) : i == 2 ? (1.0, z) : i == 3 ? (-z, 1.0) : (-1.0, -z)
            nodes = mesh.E[:, e]; m = mats[mat]
            f = point_fields(mesh.X[:, nodes], m, local_solution(dm, mesh, x, e, m), xi, eta; ps)
            w = path_eval(path, target); t = w.t; n = w.n
            st = [f.st[1] f.st[3]; f.st[3] f.st[2]]
            acc .+= [dot(t, st * t), dot(n, st * n), dot(t, st * n), f.p, f.U[1], f.U[2]]
            xy .+= [f.x, f.y]; cnt += 1
        end
        cnt > 0 || throw(ArgumentError("Station s = $target is not covered by the edges of set $set"))
        acc ./= cnt; xy ./= cnt
        push!(res.s, mod(target, L)); push!(res.x, xy[1]); push!(res.y, xy[2]); push!(res.hoop, acc[1]); push!(res.normal_stress, acc[2])
        push!(res.shear, acc[3]); push!(res.p, acc[4]); push!(res.U, acc[5:6]); push!(res.count, cnt)
    end
    res
end

"""
    chord_convergence(mesh, dm, mats, x; set, mat, angles, center) -> NamedTuple

Change of the chord length through `center` in the directions `angles` (radians, in [0, pi)), measured between
the two points where the chord meets the quadratic boundary edges of `set` (e.g. the lining intrados):
Delta d(theta) = (U(P+) - U(P-)) . e_theta. For a circle about its centre this is the diametral change
u_r(theta) + u_r(theta + pi).
"""
function chord_convergence(mesh::Mesh, dm::DofMap, mats, x; set::Symbol, mat::Int, angles, center)
    edges = edge_elements(mesh, set; mat); c = collect(Float64.(center))
    isempty(edges) && throw(ArgumentError("No edges of material $mat on set $set"))
    size_ = maximum(norm(mesh.X[:, k] - c) for k in mesh.sets[set])
    function hit(e_)
        found = nothing
        for (e, i) in edges
            a, b, m = edge_nodes(mesh, e, i)
            pa = mesh.X[:, a] - c; pb = mesh.X[:, b] - c; pm = mesh.X[:, m] - c
            A = (pa + pb) / 2 - pm; B = (pb - pa) / 2; C = pm
            cr(v) = e_[1] * v[2] - e_[2] * v[1]
            kind, zs = section_roots(cr(A), cr(B), cr(C), 1e-14 * size_)
            kind === :roots || continue
            for z in zs
                -1 - 1e-10 <= z <= 1 + 1e-10 || continue
                z = clamp(z, -1.0, 1.0); X = A * z^2 + B * z + C
                dot(X, e_) > 0 || continue
                xi, eta = i == 1 ? (z, -1.0) : i == 2 ? (1.0, z) : i == 3 ? (-z, 1.0) : (-1.0, -z)
                mm = mats[mat]; f = point_fields(mesh.X[:, mesh.E[:, e]], mm, local_solution(dm, mesh, x, e, mm), xi, eta)
                found === nothing ? (found = (U=f.U, r=dot(X, e_), n=1)) : (found = (U=found.U .+ f.U, r=found.r, n=found.n + 1))
            end
        end
        found === nothing && error("Chord does not meet the boundary set $set")
        (U=found.U ./ found.n, r=found.r)
    end
    dd = ComplexF64[]; lengths = Float64[]
    for th in angles
        e_ = [cos(th), sin(th)]; P = hit(e_); Q = hit(-e_)
        push!(dd, dot(P.U - Q.U, e_)); push!(lengths, P.r + Q.r)
    end
    (; theta=collect(Float64.(angles)), delta_d=dd, chord_length=lengths, center=Tuple(c))
end

"""
    general_lining_observations(mesh, dm, mats, x, index; s=nothing, angles, ps=1.0, ngp=2, npts=4)

Lining N, M, V of opening `index` by the Barlow-point recovery `curved_beam_recovered` (default observer; stations:
the lining-outer nodes unless `s` is given) with the direct sections `curved_beam_sections` as a diagnostic
(`beam_direct`), ground-side wall samples (hoop stress, contact stresses, pore pressure) with the recovered wall
stresses (`wall_recovered`, `boundary_recovered`), intrados hoop stress and the chord convergence of the
intrados. Uses the exact wall path of the opening (`opening_path`).
"""
function general_lining_observations(mesh::Mesh, dm::DofMap, mats, x, index; s=nothing, angles=range(0, pi; length=37)[1:end-1], ps=1.0, ngp=2, npts=4, ngp_direct=5)
    o = mesh.info[:openings][index]; path = opening_path(o)
    wallset = Symbol("wall_", index)
    st = s === nothing ? set_stations(mesh, wallset, path) : collect(Float64.(s))
    wall = boundary_samples(mesh, dm, mats, x; set=wallset, mat=1, path, s=st, ps)
    wall_rec = boundary_recovered(mesh, dm, mats, x; set=wallset, mat=1, path, s=st, ps, npts)
    if o.tl > 0
        els = mesh.info[:liner_elements][index]
        beam = curved_beam_recovered(mesh, dm, mats, x; path, tl=o.tl, elements=els, outer_set=Symbol("liner_outer_", index), s=st, ngp, npts)
        direct = curved_beam_sections(mesh, dm, mats, x; path, tl=o.tl, elements=els, s=st, ngp=ngp_direct)
        inner = boundary_samples(mesh, dm, mats, x; set=Symbol("liner_inner_", index), mat=2, path, s=st, ps)
        chords = chord_convergence(mesh, dm, mats, x; set=Symbol("liner_inner_", index), mat=2, angles, center=path.center)
    else
        beam = nothing; direct = nothing; inner = nothing
        chords = chord_convergence(mesh, dm, mats, x; set=wallset, mat=1, angles, center=path.center)
    end
    (; shape=o.shape, perimeter=path.L, joins=path.joins, center=path.center, area=path.area, beam, beam_direct=direct, wall, wall_recovered=wall_rec, intrados=inner, chords)
end
