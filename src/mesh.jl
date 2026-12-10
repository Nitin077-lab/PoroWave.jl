# Structured Q9 mesh generator: half-space with a circular cavity (optional liner),
# O-grid around the cavity, tensor-product graded grid outside, DRM layer and PML strips.
# Coordinates: x horizontal, y vertical up, ground surface y = 0, cavity centre (0, -h).

struct Mesh
    X::Matrix{Float64}              # 2 x Nn
    E::Matrix{Int}                  # 9 x Ne (Q9 connectivity)
    mat::Vector{Int}                # 1 = soil, 2 = liner
    region::Vector{Symbol}          # :interior, :layer, :exterior, :pml
    sets::Dict{Symbol,Vector{Int}}  # node sets (ordered where meaningful)
    info::Dict{Symbol,Any}
end

mutable struct NodeBuilder
    X::Vector{NTuple{2,Float64}}
    id::Dict{NTuple{2,Float64},Int}
end
NodeBuilder() = NodeBuilder(NTuple{2,Float64}[], Dict{NTuple{2,Float64},Int}())
function addnode!(nb::NodeBuilder, x, y)
    key = (x + 0.0, y + 0.0)
    get!(nb.id, key) do
        push!(nb.X, key); length(nb.X)
    end
end

"Add a node without coordinate merging (coincident nodes, e.g. a slip interface)."
addnode_new!(nb::NodeBuilder, x, y) = (push!(nb.X, (x + 0.0, y + 0.0)); length(nb.X))

"Remove nodes not referenced by any element; returns X, E and the old->new id map."
function compact_nodes(nb::NodeBuilder, elems)
    used = falses(length(nb.X))
    for el in elems, k in el; used[k] = true; end
    newid = zeros(Int, length(nb.X)); c = 0
    for k in eachindex(used)
        used[k] && (newid[k] = (c += 1))
    end
    X = zeros(2, c)
    for k in eachindex(used)
        used[k] && (X[1, newid[k]] = nb.X[k][1]; X[2, newid[k]] = nb.X[k][2])
    end
    E = reduce(hcat, [[newid[k] for k in el] for el in elems])
    X, E, newid
end

"Q9 connectivity from a (2a+1)x(2b+1) half-index node grid G[i,j] (i along xi, j along eta)."
function q9_from_grid(G::AbstractMatrix{Int}, i::Int, j::Int)
    # local element (i,j) uses half-indices 2i-1..2i+1, 2j-1..2j+1
    a, b = 2i - 1, 2j - 1
    [G[a, b], G[a+2, b], G[a+2, b+2], G[a, b+2], G[a+1, b], G[a+2, b+1], G[a+1, b+2], G[a, b+1], G[a+1, b+1]]
end

"Spacings from x0 toward x1: first h0, growth g, cap hmax, scaled to fit |x1-x0| exactly."
function graded_steps(L, h0, g, hmax)
    L <= 0 && return Float64[]
    hs = Float64[]; tot = 0.0; h = min(h0, hmax)
    while tot < L - 0.5h
        push!(hs, h); tot += h; h = min(h * g, hmax)
    end
    isempty(hs) && (hs = [L])
    hs .* (L / sum(hs))
end

"Two-sided grading over length L: first step ha at the start, hb at the end, growth g, cap hmax."
function twosided_steps(L, ha, hb, g, hmax)
    A = Float64[]; B = Float64[]; sa = sb = 0.0; a = min(ha, hmax); b = min(hb, hmax)
    while sa + sb + min(a, b) < L
        if a <= b
            push!(A, a); sa += a; a = min(a * g, hmax)
        else
            push!(B, b); sb += b; b = min(b * g, hmax)
        end
    end
    hs = vcat(A, reverse(B))
    isempty(hs) && (hs = [L])
    hs .* (L / sum(hs))
end

"Half-index coordinates (element lines plus arithmetic midpoints) from ascending line positions."
function halfpoints(lines::Vector{Float64})
    H = Float64[]
    for i in 1:length(lines)-1
        push!(H, lines[i]); push!(H, (lines[i] + lines[i+1]) / 2)
    end
    push!(H, lines[end]); H
end

"Geometric radial distribution: n elements over length L with first size dr (growth found by bisection)."
function geometric_fit(L, dr, gmax)
    if dr * 1.0001 >= L
        return 1, 1.0
    end
    n = ceil(Int, log(1 + L * (gmax - 1) / dr) / log(gmax))
    S(g) = abs(g - 1) < 1e-12 ? n * dr : dr * (g^n - 1) / (g - 1)
    lo, hi = 1.0, gmax
    if S(lo) >= L
        return n, 1.0
    end
    for _ in 1:200
        mid = (lo + hi) / 2
        S(mid) < L ? (lo = mid) : (hi = mid)
    end
    n, (lo + hi) / 2
end
gfrac(t, n, g) = abs(g - 1) < 1e-12 ? t / n : (g^t - 1) / (g^n - 1)   # t in [0, n] (element units)

"""
    tunnel_mesh(; R, h, tl=0, Nl=4, Nth=64, Ls, dr_wall=R/200, gr=1.2, gout=1.25, hmax,
                  a, d, Lx, Ly, Lpml, Npml=8)

Half-space mesh. R = 0 gives a mesh without cavity (free-field). `tl > 0` adds a liner annulus
R-tl..R of single-phase elements (material 2) bonded to the soil solid nodes on r = R.
DRM interior region: |x| < a, y > -d; one layer of elements outside it; physical domain
|x| < Lx, y > -Ly; PML beyond, thickness Lpml with Npml elements; outer edges are Dirichlet.
"""
function tunnel_mesh(; R, h, tl=0.0, Nl=4, Nth=64, Ls=nothing, dr_wall=nothing, gr=1.2, gout=1.25,
                     hmax, a, d, Lx, Ly, Lpml, Npml=8, hsq=nothing, htop=nothing, dy_surf=nothing, gsurf=1.25,
                     slip=false, ylines_extra=Float64[])
    @assert Nth % 4 == 0
    Nside = Nth ÷ 4
    cav = R > 0
    if Ls === nothing
        Ls = cav ? min(h, 2.5R) : 2.0
    end
    Ls = Ls > h - 1e-9 * h ? h : Ls                # touching the surface: exact
    touching = Ls == h
    dr_wall === nothing && (dr_wall = R / 200)
    yc = -h
    h0 = hsq === nothing ? 2Ls / Nside : hsq          # tensor element size next to the square
    @assert a > Ls && d > h + Ls && Lx > a && Ly > d
    # ---- x lines (ascending) ----
    sq = collect(range(-Ls, Ls; length=Nside + 1))
    s1 = graded_steps(a - Ls, h0, gout, hmax)
    hlx = s1[end]
    s2 = graded_steps(Lx - a - hlx, hlx, gout, hmax)
    sp = fill(Lpml / Npml, Npml)
    right = cumsum(vcat(s1, [hlx], s2, sp)) .+ Ls
    xl = vcat(-reverse(right), sq, right)
    # ---- y lines (ascending) ----
    ysq = collect(range(yc - Ls, yc + Ls; length=Nside + 1))
    if touching
        ysq[end] = 0.0
        top = Float64[]
    else
        st = dy_surf === nothing ? graded_steps(-(yc + Ls), h0, gout, htop === nothing ? hmax : htop) :
             twosided_steps(-(yc + Ls), h0, dy_surf, gsurf, htop === nothing ? hmax : htop)
        top = (yc + Ls) .+ cumsum(st); top[end] = 0.0
    end
    b1 = graded_steps(d - (h + Ls), h0, gout, hmax)
    hly = b1[end]
    b2 = graded_steps(Ly - d - hly, hly, gout, hmax)
    below = (yc - Ls) .- cumsum(vcat(b1, [hly], b2, fill(Lpml / Npml, Npml)))
    yl = vcat(reverse(below), ysq, top)
    isempty(ylines_extra) || (yl = merge_ylines(yl, ylines_extra; protect=vcat([0.0, -d, -d - hly, -Ly], cav ? ysq : [ysq[1], ysq[end]]),
                                                ymin=-Ly, forbid=cav ? (yc - Ls, yc + Ls) : nothing))
    XH = halfpoints(xl); YH = halfpoints(yl)
    # exact special lines
    xL_pml, yB_pml = Lx, -Ly
    xDRM, yDRM = a, -d
    xlay, ylay = a + hlx, -d - hly
    xout, yout = right[end], below[end]
    nb = NodeBuilder()
    G = [addnode!(nb, XH[i], YH[j]) for i in eachindex(XH), j in eachindex(YH)]
    ixL = findfirst(==(-Ls), XH); ixR = findfirst(==(Ls), XH)
    iyB = findfirst(==(yc - Ls), YH); iyT = touching ? length(YH) : findfirst(==(yc + Ls), YH)
    @assert ixL !== nothing && ixR !== nothing && iyB !== nothing && iyT !== nothing
    elems = Vector{Vector{Int}}(); mats = Int[]; regs = Symbol[]
    nx, ny = length(xl) - 1, length(yl) - 1
    for i in 1:nx, j in 1:ny
        xc = (xl[i] + xl[i+1]) / 2; ycc = (yl[j] + yl[j+1]) / 2
        if cav && -Ls < xc < Ls && yc - Ls < ycc < yc + Ls
            continue
        end
        push!(elems, q9_from_grid(G, i, j)); push!(mats, 1)
        reg = if abs(xc) > xL_pml || ycc < yB_pml
            :pml
        elseif abs(xc) < xDRM && ycc > yDRM
            :interior
        elseif (abs(xc) < xlay && ycc > ylay)
            :layer
        else
            :exterior
        end
        push!(regs, reg)
    end
    wall = Int[]; liner_in = Int[]; liner_out = Int[]; theta = Float64[]
    Nr = 0; gR = 1.0
    if cav
        n2 = 2Nside
        nj = 4n2                                   # angular half-steps
        th = [-pi / 4 + pi * j / (2n2) for j in 0:nj-1]
        sqpt = Vector{NTuple{2,Float64}}(undef, nj)
        for j in 0:nj-1
            s, k = divrem(j, n2)
            sqpt[j+1] = s == 0 ? (XH[ixR], YH[iyB+k]) : s == 1 ? (XH[ixR-k], YH[iyT]) :
                        s == 2 ? (XH[ixL], YH[iyT-k]) : (XH[ixL+k], YH[iyB])
        end
        circ = [(R * cos(t), yc + R * sin(t)) for t in th]
        Nr, gR = geometric_fit(Ls - R, dr_wall, gr)
        OG = Matrix{Int}(undef, 2Nr + 1, nj + 1)
        for t in 0:2Nr, j in 0:nj-1
            f = t == 2Nr ? 1.0 : gfrac(t / 2, Nr, gR)
            C = circ[j+1]; S = sqpt[j+1]
            x = t == 0 ? C[1] : t == 2Nr ? S[1] : C[1] + f * (S[1] - C[1])
            y = t == 0 ? C[2] : t == 2Nr ? S[2] : C[2] + f * (S[2] - C[2])
            OG[t+1, j+1] = addnode!(nb, x, y)
        end
        OG[:, nj+1] .= OG[:, 1]
        for i in 1:Nr, j in 1:Nth
            push!(elems, q9_from_grid(OG, i, j)); push!(mats, 1); push!(regs, :interior)
        end
        wall = OG[1, 1:nj]; theta = th
        if tl > 0
            LG = Matrix{Int}(undef, 2Nl + 1, nj + 1)
            for t in 0:2Nl, j in 0:nj-1
                if t == 2Nl
                    LG[t+1, j+1] = slip ? addnode_new!(nb, nb.X[OG[1, j+1]]...) : OG[1, j+1]
                else
                    r = R - tl + tl * t / (2Nl)
                    LG[t+1, j+1] = addnode!(nb, r * cos(th[j+1]), yc + r * sin(th[j+1]))
                end
            end
            LG[:, nj+1] .= LG[:, 1]
            for i in 1:Nl, j in 1:Nth
                push!(elems, q9_from_grid(LG, i, j)); push!(mats, 2); push!(regs, :interior)
            end
            liner_in = LG[1, 1:nj]
            liner_out = LG[2Nl+1, 1:nj]
        end
    end
    X, E, newid = compact_nodes(nb, elems)
    wall = [newid[k] for k in wall]; liner_in = [newid[k] for k in liner_in]; liner_out = [newid[k] for k in liner_out]
    surface = sort([k for k in 1:size(X, 2) if X[2, k] == 0.0], by=k -> X[1, k])
    outer = [k for k in 1:size(X, 2) if abs(X[1, k]) == xout || X[2, k] == yout]
    sets = Dict(:surface => surface, :wall => wall, :liner_inner => liner_in, :outer => outer, :liner_outer => liner_out)
    info = Dict{Symbol,Any}(:R => R, :h => h, :tl => tl, :yc => yc, :Ls => Ls, :Nth => Nth, :Nr => Nr, :gR => gR,
        :theta => theta, :a => a, :d => d, :Lx => Lx, :Ly => Ly, :Lpml => Lpml, :Npml => Npml,
        :xlines => xl, :ylines => yl, :layer_x => hlx, :layer_y => hly, :touching => touching, :slip => slip && tl > 0,
        :xout => xout, :yout => yout)
    Mesh(X, E, mats, regs, sets, info)
end

"""
    merge_ylines(yl, extra; protect, ymin, forbid=nothing, close=0.3)

Horizontal element lines `yl` (ascending) with the lines `extra` added (e.g. the layer boundaries of layered ground, so
that no element crosses a boundary). An extra line closer than `close` times the adjacent spacing to an existing line
replaces it, unless that line is protected (surface, DRM and layer lines, boundary-zone lines below `ymin`, the rows of
the central square), which is an error; otherwise the extra line is inserted. Extra lines must lie in ymin < y < 0 and outside the open interval `forbid`.
"""
function merge_ylines(yl, extra; protect, ymin, forbid=nothing, close=0.3)
    y = collect(Float64, yl)
    isprot(v) = v <= ymin + 1e-9 * abs(ymin) || any(p -> abs(v - p) <= 1e-9 * max(1.0, abs(p)), protect)
    for e in sort(collect(Float64, extra))
        ymin < e < 0 || throw(ArgumentError("extra element line y = $e outside the physical box ($ymin, 0)"))
        forbid === nothing || !(forbid[1] < e < forbid[2]) || throw(ArgumentError("extra element line y = $e crosses the opening square"))
        any(v -> abs(v - e) <= 1e-9 * max(1.0, abs(e)), y) && continue
        i = searchsortedfirst(y, e)                  # y[i-1] < e < y[i]
        lo, hi = y[i-1], y[i]; j = e - lo < hi - e ? i - 1 : i
        sp = j == i - 1 ? (j > 1 ? min(lo - y[j-1], hi - lo) : hi - lo) : (j < length(y) ? min(y[j+1] - hi, hi - lo) : hi - lo)
        if abs(y[j] - e) < close * sp
            isprot(y[j]) && throw(ArgumentError("extra element line y = $e is within $(abs(y[j] - e)) of the protected line " *
                                                "y = $(y[j]) (surface, DRM/layer line or central square); move one of them"))
            y[j] = e
        else
            insert!(y, i, e)
        end
    end
    issorted(y) && all(diff(y) .> 0) || throw(ArgumentError("element lines not increasing after merging"))
    y
end

"""
    polar_mesh(; rin, radii, Nth, center=(0,0), mats)

Full annulus of Q9 elements. `radii` are the element boundary radii (ascending, rin = radii[1]);
`mats[i]` is the material of radial ring i. Node sets: :inner, :outer, and :ring_k for each radius.
"""
function polar_mesh(; radii::Vector{Float64}, Nth::Int, mats::Vector{Int}, center=(0.0, 0.0))
    nb = NodeBuilder()
    nj = 2Nth
    th = [2pi * j / nj for j in 0:nj-1]
    rh = halfpoints(radii)
    PG = Matrix{Int}(undef, length(rh), nj + 1)
    for (t, r) in enumerate(rh), j in 1:nj
        PG[t, j] = addnode!(nb, center[1] + r * cos(th[j]), center[2] + r * sin(th[j]))
    end
    PG[:, nj+1] .= PG[:, 1]
    elems = Vector{Vector{Int}}(); m = Int[]
    for i in 1:length(radii)-1, j in 1:Nth
        push!(elems, q9_from_grid(PG, i, j)); push!(m, mats[i])
    end
    X = reduce(hcat, [[p[1], p[2]] for p in nb.X])
    E = reduce(hcat, elems)
    sets = Dict{Symbol,Vector{Int}}(:inner => PG[1, 1:nj], :outer => PG[end, 1:nj])
    for (i, _) in enumerate(radii)
        sets[Symbol("ring_$i")] = PG[2i-1, 1:nj]
    end
    Mesh(X, E, m, fill(:interior, length(m)), sets, Dict{Symbol,Any}(:theta => th, :radii => radii, :center => center))
end

"Structured mesh of a rectangle [x0,x1]x[y0,y1] with nx x ny Q9 elements and an optional smooth
interior distortion map (x,y) -> (x,y) applied to all nodes (curved isoparametric elements)."
function rect_mesh(x0, x1, y0, y1, nx, ny; distort=nothing)
    nb = NodeBuilder()
    XH = collect(range(x0, x1; length=2nx + 1)); YH = collect(range(y0, y1; length=2ny + 1))
    G = Matrix{Int}(undef, length(XH), length(YH))
    for i in eachindex(XH), j in eachindex(YH)
        x, y = XH[i], YH[j]
        if distort !== nothing
            x, y = distort(x, y)
        end
        G[i, j] = addnode!(nb, x, y)
    end
    elems = [q9_from_grid(G, i, j) for i in 1:nx for j in 1:ny]
    X = reduce(hcat, [[p[1], p[2]] for p in nb.X]); E = reduce(hcat, elems)
    sets = Dict{Symbol,Vector{Int}}(:left => G[1, :], :right => G[end, :], :bottom => G[:, 1], :top => G[:, end])
    Mesh(X, E, ones(Int, size(E, 2)), fill(:interior, size(E, 2)), sets, Dict{Symbol,Any}())
end

"""Mesh statistics: element count per region, size range (edge lengths), min Jacobian ratio, max aspect.
The Jacobians use the element's own geometry map: Q9 shape derivatives for 9-node and Q8 (serendipity)
derivatives for 8-node elements."""
function mesh_report(m::Mesh)
    ne = size(m.E, 2)
    nn = size(m.E, 1)
    nn in (8, 9) || throw(ArgumentError("mesh_report supports 8- and 9-node quadrilaterals, got $nn nodes"))
    shp = nn == 8 ? :Q8 : :Q9
    hmin, hmax = Inf, 0.0; jratio = Inf; aspect = 0.0
    hmin_soil_wall = Inf
    for e in 1:ne
        Xe = m.X[:, m.E[:, e]]
        L1 = hypot(Xe[1, 2] - Xe[1, 1], Xe[2, 2] - Xe[2, 1]); L2 = hypot(Xe[1, 3] - Xe[1, 2], Xe[2, 3] - Xe[2, 2])
        L3 = hypot(Xe[1, 4] - Xe[1, 3], Xe[2, 4] - Xe[2, 3]); L4 = hypot(Xe[1, 1] - Xe[1, 4], Xe[2, 1] - Xe[2, 4])
        lo, hi = min(L1, L2, L3, L4), max(L1, L2, L3, L4)
        hmin = min(hmin, lo); hmax = max(hmax, hi); aspect = max(aspect, hi / lo)
        js = Float64[]
        for (xi, eta, _) in gauss2d(3)
            _, dN = shape(shp, xi, eta)
            dj, _ = jacobian(Xe, dN); push!(js, dj)
        end
        for k in 1:nn
            _, dN = shape(shp, REF_XI[k], REF_ETA[k])
            dj, _ = jacobian(Xe, dN); push!(js, dj)
        end
        minimum(js) > 0 || error("element $e has non-positive Jacobian")
        jratio = min(jratio, minimum(js) / maximum(js))
    end
    counts = Dict(r => count(==(r), m.region) for r in unique(m.region))
    (; nodes=size(m.X, 2), elements=ne, counts, hmin, hmax, min_jacobian_ratio=jratio, max_aspect=aspect)
end
