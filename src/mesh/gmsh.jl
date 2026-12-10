# Gmsh .msh 4.1 ASCII import / export for the Mesh struct.
#
# Elements: 9-node quads (Gmsh type 10) -> Q9 (mixed element); 8-node quads (type 16) -> the Q8 path
# (UWQ8 / ElasticQ8R); triangles and first-order quads are rejected. The Gmsh node order of both types
# (corners, mid-edges 1-2, 2-3, 3-4, 4-1, centre) is the order of shapes.jl.
# Physical groups: 2-D names give info[:groups] (element lists), the material id (`materials`) and the region
# (`regions`); 1-D names give info[:edges] (element, local edge 1..4) and ordered node sets.
# The struct is unchanged; the tunnel-specific info keys (:R, :yc, :Lx, ...) come from keyword parameters or from
# the wall loop, so that run_tunnel(...; mesh=read_gmsh(...)) works unchanged.

const GMSH_QUAD_NODES = Dict(10 => 9, 16 => 8)
const GMSH_LINE_NODES = Dict(1 => 2, 8 => 3)
const GMSH_REJECTED = Dict(2 => "3-node triangle", 9 => "6-node triangle", 20 => "9-node triangle", 21 => "10-node triangle",
                           3 => "4-node quad (first order; set Mesh.ElementOrder = 2)", 36 => "16-node quad (third order)")
const DEFAULT_MATERIALS = Dict("soil" => 1, "liner" => 2)
const DEFAULT_REGIONS = Dict("interior" => :interior, "layer" => :layer, "exterior" => :exterior, "pml" => :pml, "absorb" => :absorb)
const DEFAULT_CANONICAL = [("wall", 1), ("liner_inner", 2)]
const GMSH_TUNNEL_SETS = (:surface, :wall, :liner_inner, :outer, :liner_outer)

# ---------------------------------------------------------------- parsing

"Parse a .msh 4.1 ASCII file: nodes, 2-D quads, 1-D lines, physical names and entity -> physical-tag map."
function parse_msh(path::AbstractString)
    L = readlines(path)
    n = length(L); i = 1
    nxt() = (s = L[i]; i += 1; s)
    function skip_to_end(name)
        while i <= n && strip(L[i]) != "\$End" * name
            i += 1
        end
        i <= n || error("read_gmsh: missing \$End$name in $path")
        i += 1
    end
    version = ""
    physnames = Dict{Tuple{Int,Int},String}()
    entphys = Dict{Tuple{Int,Int},Vector{Int}}()
    nodetags = Int[]; coords = Float64[]
    quads = Tuple{Int,Int,Vector{Int}}[]      # (element tag, entity tag, node tags)
    lines = Tuple{Int,Int,Vector{Int}}[]
    element_tags = Set{Int}()
    while i <= n
        s = strip(nxt())
        isempty(s) && continue
        if s == "\$MeshFormat"
            t = split(nxt())
            version = String(t[1])
            parse(Int, t[2]) == 0 || error("read_gmsh: binary .msh not supported, write ASCII (Mesh.Binary = 0)")
            startswith(version, "4.1") || error("read_gmsh: msh version $version not supported, use 4.1 (Mesh.MshFileVersion = 4.1)")
            skip_to_end("MeshFormat")
        elseif s == "\$PhysicalNames"
            np = parse(Int, strip(nxt()))
            for _ in 1:np
                t = split(nxt(); limit=3)
                physnames[(parse(Int, t[1]), parse(Int, t[2]))] = String(strip(t[3], ['"', ' ', '\t', '\r']))
            end
            skip_to_end("PhysicalNames")
        elseif s == "\$Entities"
            np, nc, ns, nv = parse.(Int, split(nxt())[1:4])
            for _ in 1:np
                t = split(nxt()); k = parse(Int, t[5])
                entphys[(0, parse(Int, t[1]))] = parse.(Int, t[6:5+k])
            end
            for (dim, cnt) in ((1, nc), (2, ns), (3, nv))
                for _ in 1:cnt
                    t = split(nxt()); k = parse(Int, t[8])
                    entphys[(dim, parse(Int, t[1]))] = parse.(Int, t[9:8+k])
                end
            end
            skip_to_end("Entities")
        elseif s == "\$Nodes"
            nb = parse(Int, split(nxt())[1])
            for _ in 1:nb
                t = split(nxt()); param = parse(Int, t[3]); m = parse(Int, t[4])
                for _ in 1:m
                    push!(nodetags, parse(Int, strip(nxt())))
                end
                for _ in 1:m
                    t = split(nxt())
                    push!(coords, parse(Float64, t[1]), parse(Float64, t[2]), parse(Float64, t[3]))
                end
            end
            skip_to_end("Nodes")
        elseif s == "\$Elements"
            nb = parse(Int, split(nxt())[1])
            for _ in 1:nb
                t = split(nxt()); dim = parse(Int, t[1]); etag = parse(Int, t[2]); etype = parse(Int, t[3]); m = parse(Int, t[4])
                for _ in 1:m
                    t = split(nxt())
                    tag = parse(Int, t[1]); nodes = parse.(Int, t[2:end])
                    tag in element_tags && error("read_gmsh: duplicate element label $tag")
                    push!(element_tags,tag)
                    if dim == 2
                        if haskey(GMSH_QUAD_NODES, etype)
                            length(nodes) == GMSH_QUAD_NODES[etype] || error("read_gmsh: element $tag has $(length(nodes)) nodes, expected $(GMSH_QUAD_NODES[etype])")
                            push!(quads, (tag, etag, nodes))
                        elseif haskey(GMSH_REJECTED, etype)
                            error("read_gmsh: element $tag is a $(GMSH_REJECTED[etype]); only 9-node (type 10) or 8-node (type 16) quads are accepted")
                        else
                            error("read_gmsh: unsupported 2-D element type $etype (element $tag)")
                        end
                    elseif dim == 1
                        haskey(GMSH_LINE_NODES, etype) && push!(lines, (tag, etag, nodes))
                    elseif dim == 3
                        error("read_gmsh: 3-D elements are not supported")
                    end
                end
            end
            skip_to_end("Elements")
        elseif startswith(s, "\$") && !startswith(s, "\$End")
            skip_to_end(s[2:end])          # unknown section (Periodic, PartitionedEntities, ...)
        end
    end
    isempty(version) && error("read_gmsh: no \$MeshFormat section in $path")
    isempty(quads) && error("read_gmsh: no 2-D quadrilateral elements in $path")
    Nn = length(nodetags)
    length(unique(nodetags)) == Nn || error("read_gmsh: duplicate node labels")
    length(unique(first.(quads))) == length(quads) || error("read_gmsh: duplicate element labels")
    all(isfinite, coords) || error("read_gmsh: nonfinite coordinates")
    X = reshape(coords, 3, Nn)[1:2, :]
    maximum(abs, view(reshape(coords, 3, Nn), 3, :)) < 1e-12 * max(1.0, maximum(abs, X)) || error("read_gmsh: nonplanar geometry is outside the 2-D plane-strain scope")
    (; version, physnames, entphys, nodetags, X, quads, lines)
end

# ---------------------------------------------------------------- geometry helpers

"Signed area of the corner polygon of element e (positive = CCW)."
function corner_area(X, E, e)
    a = 0.0
    for i in 1:4
        j = mod1(i + 1, 4)
        a += X[1, E[i, e]] * X[2, E[j, e]] - X[1, E[j, e]] * X[2, E[i, e]]
    end
    a / 2
end

"Reverse the orientation of element e (new order 1,4,3,2 / 8,7,6,5 / 9) in place."
function reverse_element!(E, e)
    perm = size(E, 1) == 9 ? (1, 4, 3, 2, 8, 7, 6, 5, 9) : (1, 4, 3, 2, 8, 7, 6, 5)
    E[:, e] = E[collect(perm), e]
end

"Cyclic rotation of the local numbering of element e so that its local edge i becomes local edge 4 (xi = -1);
returns the function mapping an old local edge index to the new one."
function rotate_element!(E, e, i)
    r = i
    corners = [E[mod1(m + r, 4), e] for m in 1:4]
    mids = [E[4+mod1(m + r, 4), e] for m in 1:4]
    E[1:4, e] = corners; E[5:8, e] = mids
    j -> mod1(j - r, 4)
end

"Node-order compatibility with shapes.jl: midside nodes near the chords of their corner pairs, centre node near the
mean of the corners. Errors name the Gmsh element tag."
function check_node_order(X, E, tags)
    for e in axes(E, 2)
        for i in 1:4
            a, b, m = edge_nodes(E, e, i)
            cx = (X[1, a] + X[1, b]) / 2; cy = (X[2, a] + X[2, b]) / 2
            chord = hypot(X[1, b] - X[1, a], X[2, b] - X[2, a])
            hypot(X[1, m] - cx, X[2, m] - cy) <= 0.3 * chord ||
                error("read_gmsh: element $(tags[e]): node $(4+i) is not the midside node of edge $i (node order incompatible with shapes.jl)")
        end
        if size(E, 1) == 9
            mx = sum(X[1, E[k, e]] for k in 1:4) / 4; my = sum(X[2, E[k, e]] for k in 1:4) / 4
            rmax = maximum(hypot(X[1, E[k, e]] - mx, X[2, E[k, e]] - my) for k in 1:4)
            hypot(X[1, E[9, e]] - mx, X[2, E[9, e]] - my) <= 0.5 * rmax ||
                error("read_gmsh: element $(tags[e]): node 9 is not the centre node")
        end
    end
end

"Positive Jacobian at the Gauss points and the reference nodes of every element (Q9 or Q8); returns min detJ ratio."
function check_jacobians(X, E, tags)
    nn = size(E, 1); shp = nn == 8 ? :Q8 : :Q9
    jr = Inf
    for e in axes(E, 2)
        Xe = X[:, E[:, e]]
        js = Float64[]
        for (xi, eta, _) in gauss2d(3)
            _, dN = shape(shp, xi, eta); push!(js, jacobian(Xe, dN)[1])
        end
        for k in 1:nn
            _, dN = shape(shp, REF_XI[k], REF_ETA[k]); push!(js, jacobian(Xe, dN)[1])
        end
        minimum(js) > 0 || error("read_gmsh: element $(tags[e]) has a non-positive Jacobian after orientation")
        jr = min(jr, minimum(js) / maximum(js))
    end
    jr
end

"""
Order quadratic line segments (a, b, m) into node chains (corner, midside, corner, ...). Closed loops are oriented
CCW about their centroid and start at the corner nearest to the direction -pi/4 from the centroid (the tunnel_mesh
wall convention, theta = -pi/4 first); open chains start at the end with the smaller (x, y). Several components are
concatenated. Returns (nodes, closed::Bool for a single closed loop).
"""
function chain_segments(segs::Vector{NTuple{3,Int}}, X)
    isempty(segs) && return Int[], false
    adj = Dict{Int,Vector{Int}}()
    for (s, (a, b, _)) in enumerate(segs)
        push!(get!(adj, a, Int[]), s); push!(get!(adj, b, Int[]), s)
    end
    if any(length(v) > 2 for v in values(adj))
        @warn "chain_segments: branching edge set, nodes returned unordered"
        return unique(vcat([[a, m, b] for (a, b, m) in segs]...)), false
    end
    used = falses(length(segs))
    other(s, k) = segs[s][1] == k ? segs[s][2] : segs[s][1]
    function walk(k0, s0)
        seq = [k0]; k = k0; s = s0
        while true
            used[s] = true; push!(seq, segs[s][3]); k = other(s, k)
            k == k0 && return seq, true
            push!(seq, k)
            cand = [t for t in adj[k] if !used[t]]
            isempty(cand) && return seq, false
            s = cand[1]
        end
    end
    comps = Vector{Int}[]; nclosed = 0
    ends = sort([k for (k, v) in adj if length(v) == 1], by=k -> (X[1, k], X[2, k]))
    for k0 in ends
        c = [t for t in adj[k0] if !used[t]]
        isempty(c) && continue
        push!(comps, walk(k0, c[1])[1])
    end
    while !all(used)
        s0 = findfirst(!, used)
        seq, closed = walk(segs[s0][1], s0)
        closed || error("chain_segments: inconsistent segment set")
        corners = seq[1:2:end]
        xc = sum(X[1, k] for k in corners) / length(corners); yc = sum(X[2, k] for k in corners) / length(corners)
        area = sum(X[1, corners[i]] * X[2, corners[mod1(i + 1, end)]] - X[1, corners[mod1(i + 1, end)]] * X[2, corners[i]] for i in eachindex(corners))
        area < 0 && (seq = vcat(seq[1], reverse(seq[2:end])))
        corners = seq[1:2:end]
        dev = [abs(rem2pi(atan(X[2, k] - yc, X[1, k] - xc) + pi / 4, RoundNearest)) for k in corners]
        i0 = argmin(dev)
        push!(comps, circshift(seq, -2(i0 - 1))); nclosed += 1
    end
    vcat(comps...), (length(comps) == 1 && nclosed == 1)
end

# ---------------------------------------------------------------- reader

"""
    read_gmsh(path; R=nothing, h=nothing, yc=nothing, tl=0.0, a=nothing, d=nothing, Lx=nothing, Ly=nothing,
              Lpml=nothing, Npml=nothing, materials=DEFAULT_MATERIALS, regions=DEFAULT_REGIONS,
              canonical=DEFAULT_CANONICAL, default_mat=nothing, verbose=false, geometry=:circle, halfspace=true) -> Mesh

Read a Gmsh .msh 4.1 ASCII mesh of 9-node quads (type 10 -> Q9) or 8-node quads (type 16 -> Q8 path).

Physical groups (names): 2-D groups named as keys of `materials` set `mesh.mat` (every element needs exactly one,
or `default_mat`); 2-D groups named as keys of `regions` set `mesh.region`; elements without a region group are
classified geometrically from the boxes (a, d) (DRM interior, with the one-element :layer = non-interior elements
touching an interior node) and (Lx, Ly) (:pml outside), the rest :exterior. All 2-D names are kept in
`mesh.info[:groups]`. 1-D groups give `mesh.info[:edges][name]` = [(element, local edge), ...] (both owners of an
interface edge) and the ordered node sets `mesh.sets[Symbol(name)]` (closed loops CCW from theta = -pi/4, open chains
from the smaller x); surface and outer are required; wall is required for a declared tunnel, with liner sets for a declared liner.

Import checks: positive Jacobian (reversed quads are re-ordered 1,4,3,2 and counted in info[:reversed]), node order
compatible with shapes.jl, closed wall loop, mesh_report (info[:report]). `canonical` = [(edge set, material), ...]:
the elements of that material owning an edge of the set are rotated so that the edge is local edge 4 (xi = -1), and
the rotation is propagated through the opposite edges (edge 2) of the same material; this is what wall_fields,
wall_traction_load!, weak_sealed_wall! and ring_resultants assume of tunnel_mesh (wall at xi = -1, xi radial).

info keys for run_tunnel: :R (given or the mean wall radius), :h, :yc (given, -h, or the wall centroid), :tl, :a, :d,
:Lx, :Ly, :Lpml, :Npml, :slip = false, :theta (wall angles), :Nth, :groups, :edges, :source.
"""
function read_gmsh(path::AbstractString; R=nothing, h=nothing, yc=nothing, tl=0.0, a=nothing, d=nothing, Lx=nothing,
                   Ly=nothing, Lpml=nothing, Npml=nothing, materials=DEFAULT_MATERIALS, regions=DEFAULT_REGIONS,
                   canonical=DEFAULT_CANONICAL, default_mat=nothing, verbose=false, geometry=:circle, halfspace=true)
    geometry in (:circle,:general) || error("Unsupported geometry contract")
    raw = parse_msh(path)
    X = raw.X
    idx = Dict(t => k for (k, t) in enumerate(raw.nodetags))
    quads = sort(raw.quads, by=first)
    tags = first.(quads)
    nn = length(quads[1][3])
    all(length(q[3]) == nn for q in quads) || error("read_gmsh: mixed 8- and 9-node quads in $path")
    E = Matrix{Int}(undef, nn, length(quads))
    for (e, q) in enumerate(quads), k in 1:nn
        E[k, e] = get(idx, q[3][k]) do
            error("read_gmsh: element $(q[1]) references unknown node $(q[3][k])")
        end
    end
    length(unique(vec(E))) == size(X,2) || error("read_gmsh: nodes not used by any quadratic element would create unsupported unconstrained DOFs")
    ne = size(E, 2)
    # physical names per element
    names2(etag) = [raw.physnames[(2, p)] for p in get(raw.entphys, (2, etag), Int[]) if haskey(raw.physnames, (2, p))]
    groups = Dict{String,Vector{Int}}()
    mat = zeros(Int, ne); region = Vector{Union{Nothing,Symbol}}(nothing, ne)
    for (e, q) in enumerate(quads)
        nm = names2(q[2])
        for s in nm
            push!(get!(groups, s, Int[]), e)
        end
        ms = [materials[s] for s in nm if haskey(materials, s)]
        if length(ms) == 1
            mat[e] = ms[1]
        elseif isempty(ms)
            default_mat === nothing && error("read_gmsh: element $(q[1]) is in no material physical group $(collect(keys(materials))); give default_mat=")
            mat[e] = default_mat
        else
            error("read_gmsh: element $(q[1]) is in several material groups")
        end
        rs = [regions[s] for s in nm if haskey(regions, s)]
        length(rs) <= 1 || error("read_gmsh: element $(q[1]) is in several region groups")
        isempty(rs) || (region[e] = rs[1])
    end
    # orientation and node order
    nrev = 0
    for e in 1:ne
        corner_area(X, E, e) < 0 && (reverse_element!(E, e); nrev += 1)
    end
    check_node_order(X, E, tags)
    # regions: geometric fallback
    geometry===:general && any(isnothing,region) && error("General mesh requires explicit region groups on every element")
    if any(isnothing, region)
        (a !== nothing && d !== nothing) || error("read_gmsh: elements without a region physical group ($(collect(keys(regions)))); give a, d (and Lx, Ly) for the geometric classification")
        xc = [sum(X[1, E[k, e]] for k in 1:4) / 4 for e in 1:ne]; ycen = [sum(X[2, E[k, e]] for k in 1:4) / 4 for e in 1:ne]
        for e in 1:ne
            region[e] === nothing || continue
            if Lx !== nothing && Ly !== nothing && (abs(xc[e]) > Lx || ycen[e] < -Ly)
                region[e] = :pml
            elseif abs(xc[e]) < a && ycen[e] > -d
                region[e] = :interior
            end
        end
        innode = falses(size(X, 2))
        for e in 1:ne
            region[e] === :interior && (innode[E[:, e]] .= true)
        end
        for e in 1:ne
            region[e] === nothing || continue
            region[e] = any(innode[E[k, e]] for k in 1:nn) ? :layer : :exterior
        end
    end
    region = Symbol[r for r in region]
    # edge sets from the 1-D physical groups
    tab = edge_table(E)
    edges = Dict{String,Vector{Tuple{Int,Int}}}()
    segs = Dict{String,Vector{NTuple{3,Int}}}()
    for (tag, etag, nodes) in raw.lines
        nm = [raw.physnames[(1, p)] for p in get(raw.entphys, (1, etag), Int[]) if haskey(raw.physnames, (1, p))]
        isempty(nm) && continue
        na, nb = idx[nodes[1]], idx[nodes[2]]
        owners = get(tab, minmax(na, nb), nothing)
        owners === nothing && error("read_gmsh: line element $tag (nodes $(nodes[1]), $(nodes[2])) is not an edge of any quad")
        e1, i1 = owners[1]
        m = edge_nodes(E, e1, i1)[3]
        if length(nodes) == 3
            idx[nodes[3]] == m || error("read_gmsh: line element $tag: midside node differs from the quad's midside node")
        end
        for s in nm
            append!(get!(edges, s, Tuple{Int,Int}[]), owners)
            push!(get!(segs, s, NTuple{3,Int}[]), (na, nb, m))
        end
    end
    for (s, v) in edges
        edges[s] = unique(v)
    end
    for (s, v) in segs
        segs[s] = unique(v)
    end
    # canonical local numbering (wall edge = local edge 4, propagated radially)
    nrot = 0
    # All prescribed walls of one material must seed the SAME traversal.
    # Sequential traversals can reach and reorient a previously canonical wall
    # through the connected soil between multiple openings.
    for m in unique(last.(canonical))
        names=[s for (s,mm) in canonical if mm==m && haskey(edges,s)]
        isempty(names) || (nrot += canonical_orientation!(E, edges, names, m, mat))
    end
    # node sets
    sets = Dict{Symbol,Vector{Int}}()
    closed = Dict{String,Bool}()
    for (s, v) in segs
        nodes, cl = chain_segments(v, X)
        sets[Symbol(s)] = nodes; closed[s] = cl
    end
    for s in GMSH_TUNNEL_SETS
        haskey(sets, s) || (sets[s] = Int[])
    end
    for required in (halfspace ? (:outer,:surface) : (:outer,))
        !isempty(sets[required]) || error("read_gmsh: missing required half-space boundary set $required")
    end
    R !== nothing && R > 0 && isempty(sets[:wall]) && error("read_gmsh: a declared tunnel needs a wall set")
    if geometry===:circle && haskey(closed, "wall")
        closed["wall"] || error("read_gmsh: the wall edge set is not a single closed loop")
        iseven(length(sets[:wall])) || error("read_gmsh: wall loop with an odd number of nodes")
    end
    if geometry===:circle && tl > 0
        !isempty(sets[:liner_outer]) && !isempty(sets[:liner_inner]) || error("read_gmsh: missing liner boundary sets")
        Set(sets[:wall]) == Set(sets[:liner_outer]) || error("read_gmsh: imported slip topology is not supported; use tunnel_mesh for slip")
    end
    # tunnel geometry keys
    wall = sets[:wall]
    if yc === nothing
        yc = h !== nothing ? -h : (isempty(wall) ? 0.0 : sum(X[2, k] for k in wall[1:2:end]) / length(wall[1:2:end]))
    end
    h === nothing && (h = -yc)
    if R === nothing
        R = isempty(wall) ? 0.0 : sum(hypot(X[1, k], X[2, k] - yc) for k in wall) / length(wall)
    end
    if geometry===:circle && !isempty(wall)
        isfinite(R) && R > 0 && isfinite(yc) || error("read_gmsh: invalid circular wall geometry")
        maximum(abs(hypot(X[1,k],X[2,k]-yc)-R) for k in wall) <= 1e-9*R || error("read_gmsh: wall nodes do not match the declared circular geometry")
    end
    theta = [atan(X[2, k] - yc, X[1, k]) for k in wall]
    jr = check_jacobians(X, E, tags)
    info = Dict{Symbol,Any}(:R => R, :h => h, :yc => yc, :tl => tl, :a => a, :d => d, :Lx => Lx, :Ly => Ly, :Lpml => Lpml,
        :Npml => Npml, :slip => false, :theta => theta, :Nth => length(wall) ÷ 2, :groups => groups, :edges => edges,
        :source => String(path), :gmsh_version => raw.version, :node_tags => raw.nodetags, :element_tags => tags,
        :reversed => nrev, :rotated => nrot, :min_jacobian_ratio => jr, :q8 => nn == 8)
    mesh = Mesh(X, E, mat, region, sets, info)
    nn == 9 && (info[:report] = mesh_report(mesh))
    if verbose
        @printf("  read_gmsh: %d nodes, %d %d-node quads, %d reversed, %d rotated; groups %s; edge sets %s\n", size(X, 2), ne, nn,
            nrev, nrot, join(sort(collect(keys(groups))), ","), join(sort(collect(keys(edges))), ","))
    end
    mesh
end

"""
Rotate the elements of material `m` owning an edge of set `s` so that the edge is local edge 4, then propagate
through the opposite edge (local edge 2) to the neighbours of the same material (structured layers: xi stays the
through-thickness direction). A list of sets seeds them simultaneously so a second
opening cannot overwrite the first opening's canonical wall numbering. All entries of `edges` are renumbered. Returns the number of rotated elements.
"""
function canonical_orientation!(E, edges, s, m, mat)
    byel = Dict{Int,Vector{Tuple{String,Int}}}()          # element -> [(set, position in that set's vector)]
    for (name, v) in edges, (p, (e, _)) in enumerate(v)
        push!(get!(byel, e, Tuple{String,Int}[]), (name, p))
    end
    function rotate!(e, i)
        i == 4 && return 0
        f = rotate_element!(E, e, i)
        for (name, p) in get(byel, e, Tuple{String,Int}[])
            ee, j = edges[name][p]
            edges[name][p] = (ee, f(j))
        end
        1
    end
    tab = edge_table(E)     # keys are node pairs: invariant under rotation
    visited = Set{Int}(); queue = Tuple{Int,Int}[]
    names=s isa AbstractVector ? s : [s]
    for name in names, (e, i) in edges[name]
        mat[e] == m || continue
        if e in visited
            previous=only(q[2] for q in queue if q[1]==e)
            previous==i && continue
            length(names)>1 && error("read_gmsh: conflicting canonical wall edges on element $e")
            @warn "read_gmsh: element $e owns two edges of the set $name; only the first is made local edge 4"
            continue
        end
        push!(visited, e); push!(queue, (e, i))
    end
    count = 0
    while !isempty(queue)
        e, i = popfirst!(queue)
        count += rotate!(e, i)
        a, b, _ = edge_nodes(E, e, 2)                 # opposite edge, now local edge 2
        for (e2, _) in get(tab, minmax(a, b), Tuple{Int,Int}[])
            (e2 == e || mat[e2] != m || e2 in visited) && continue
            # local index of the shared edge in e2 (current numbering)
            i2 = findfirst(j -> minmax(edge_nodes(E, e2, j)[1], edge_nodes(E, e2, j)[2]) == minmax(a, b), 1:4)
            push!(visited, e2); push!(queue, (e2, i2))
        end
    end
    count
end

# ---------------------------------------------------------------- writer

"""
    write_msh(mesh, path; matnames=Dict(1 => "soil", 2 => "liner"))

Write a Mesh as Gmsh .msh 4.1 ASCII: one discrete surface per (material, region) pair carrying two physical groups
(material name, region name), one discrete curve per node set with 3-node line elements on the element edges of
the set (physical group = set name). Element tags are the element indices, node tags the node indices, so that
`read_gmsh(write_msh(mesh))` returns identical X, E, mat, region (round trip). Q9 -> type 10, Q8 -> type 16.
"""
function write_msh(mesh::Mesh, path::AbstractString; matnames=Dict(1 => "soil", 2 => "liner"))
    nn = size(mesh.E, 1); ne = size(mesh.E, 2); Nn = size(mesh.X, 2)
    etype = nn == 9 ? 10 : 16
    # surfaces
    pairs = unique([(mesh.mat[e], mesh.region[e]) for e in 1:ne])
    sort!(pairs, by=p -> (p[1], string(p[2])))
    phys = Tuple{Int,Int,String}[]                       # (dim, tag, name)
    ptag = Dict{Tuple{Int,String},Int}()
    function physid(dim, name)
        get!(ptag, (dim, name)) do
            push!(phys, (dim, length(phys) + 1, name)); length(phys)
        end
    end
    surf = [(s, physid(2, get(matnames, p[1], "mat$(p[1])")), physid(2, string(p[2]))) for (s, p) in enumerate(pairs)]
    surf_of = Dict(p => s for (s, p) in enumerate(pairs))
    # curves: node sets with at least one element edge
    curves = Tuple{Int,Int,Vector{NTuple{3,Int}}}[]       # (curve tag, physical tag, segments)
    for s in sort(collect(keys(mesh.sets)), by=string)
        isempty(mesh.sets[s]) && continue
        seen = Set{Tuple{Int,Int}}(); segs = NTuple{3,Int}[]
        for (e, i) in edge_elements(mesh, s)
            a, b, m = edge_nodes(mesh, e, i)
            key = minmax(a, b)
            key in seen && continue
            push!(seen, key); push!(segs, (a, b, m))
        end
        isempty(segs) && continue
        push!(curves, (length(curves) + 1, physid(1, string(s)), segs))
    end
    bbox(nodes) = (minimum(mesh.X[1, nodes]), minimum(mesh.X[2, nodes]), maximum(mesh.X[1, nodes]), maximum(mesh.X[2, nodes]))
    open(path, "w") do io
        println(io, "\$MeshFormat\n4.1 0 8\n\$EndMeshFormat")
        println(io, "\$PhysicalNames\n", length(phys))
        for (dim, tag, name) in phys
            println(io, dim, " ", tag, " \"", name, "\"")
        end
        println(io, "\$EndPhysicalNames")
        println(io, "\$Entities\n0 ", length(curves), " ", length(surf), " 0")
        for (ct, pt, segs) in curves
            nodes = unique(vcat([[a, b, m] for (a, b, m) in segs]...))
            x0, y0, x1, y1 = bbox(nodes)
            @printf(io, "%d %.17g %.17g 0 %.17g %.17g 0 1 %d 0\n", ct, x0, y0, x1, y1, pt)
        end
        for (st, pm, pr) in surf
            els = [e for e in 1:ne if surf_of[(mesh.mat[e], mesh.region[e])] == st]
            x0, y0, x1, y1 = bbox(unique(vec(mesh.E[:, els])))
            @printf(io, "%d %.17g %.17g 0 %.17g %.17g 0 2 %d %d 0\n", st, x0, y0, x1, y1, pm, pr)
        end
        println(io, "\$EndEntities")
        println(io, "\$Nodes\n1 ", Nn, " 1 ", Nn)
        println(io, "2 1 0 ", Nn)
        for k in 1:Nn
            println(io, k)
        end
        for k in 1:Nn
            @printf(io, "%.17g %.17g 0\n", mesh.X[1, k], mesh.X[2, k])
        end
        println(io, "\$EndNodes")
        nlines = sum(length(c[3]) for c in curves; init=0)
        println(io, "\$Elements\n", length(surf) + length(curves), " ", ne + nlines, " 1 ", ne + nlines)
        for (st, _, _) in surf
            els = [e for e in 1:ne if surf_of[(mesh.mat[e], mesh.region[e])] == st]
            println(io, "2 ", st, " ", etype, " ", length(els))
            for e in els
                print(io, e)
                for k in 1:nn
                    print(io, " ", mesh.E[k, e])
                end
                println(io)
            end
        end
        tag = ne
        for (ct, _, segs) in curves
            println(io, "1 ", ct, " 8 ", length(segs))
            for (a, b, m) in segs
                tag += 1
                println(io, tag, " ", a, " ", b, " ", m)
            end
        end
        println(io, "\$EndElements")
    end
    path
end
