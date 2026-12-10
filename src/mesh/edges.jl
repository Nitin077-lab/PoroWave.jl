# Element edge sets and nodal normals for any Q9 / Q8 mesh (topological and geometric; no tunnel geometry).
#
# Local edge i of an element (CCW node order of shapes.jl): corners (i, i+1) with midside node 4+i, i.e.
# edge 1 = (1, 2, 5), edge 2 = (2, 3, 6), edge 3 = (3, 4, 7), edge 4 = (4, 1, 8). Edge 4 is the xi = -1 edge
# (nodes 1, 8, 4) that wall_fields / wall_traction_load! take as the wall edge.

const EDGE_NODES = ((1, 2, 5), (2, 3, 6), (3, 4, 7), (4, 1, 8))

"Global node ids (start corner, end corner, midside) of local edge i of element e."
edge_nodes(E::AbstractMatrix{Int}, e::Int, i::Int) = (E[EDGE_NODES[i][1], e], E[EDGE_NODES[i][2], e], E[EDGE_NODES[i][3], e])
edge_nodes(mesh::Mesh, e::Int, i::Int) = edge_nodes(mesh.E, e, i)

"Dictionary (min corner, max corner) -> [(element, local edge), ...] over all element edges."
function edge_table(E::AbstractMatrix{Int})
    tab = Dict{Tuple{Int,Int},Vector{Tuple{Int,Int}}}()
    for e in axes(E, 2), i in 1:4
        a, b, _ = edge_nodes(E, e, i)
        push!(get!(tab, minmax(a, b), Tuple{Int,Int}[]), (e, i))
    end
    tab
end

"""
    edge_elements(mesh, set; mat=nothing) -> Vector{Tuple{Int,Int}}

(element, local edge 1..4) pairs of a boundary or interface set. Uses `mesh.info[:edges][string(set)]` when the
mesh carries edge sets (Gmsh import), otherwise the element edges whose three nodes all belong to
`mesh.sets[set]` (works for tunnel_mesh / polar_mesh). An interface edge is owned by the elements on both sides;
`mat` keeps only the edges of elements with that material id.
"""
function edge_elements(mesh::Mesh, set::Symbol; mat=nothing)
    edges = if haskey(mesh.info, :edges) && haskey(mesh.info[:edges], string(set))
        copy(mesh.info[:edges][string(set)])
    else
        pos = Set(mesh.sets[set])
        out = Tuple{Int,Int}[]
        for e in axes(mesh.E, 2), i in 1:4
            all(in(pos), edge_nodes(mesh, e, i)) && push!(out, (e, i))
        end
        out
    end
    mat === nothing ? edges : filter(t -> mesh.mat[t[1]] == mat, edges)
end

"""
    edge_normal(mesh, e, i, s) -> (nx, ny)

Unit outward normal of the quadratic edge i of element e at the edge coordinate s in [-1, 1] (-1 = start corner,
0 = midside, +1 = end corner). Outward = out of the element, which requires the CCW node order (positive Jacobian).
"""
function edge_normal(mesh::Mesh, e::Int, i::Int, s::Real)
    a, b, m = edge_nodes(mesh, e, i)
    ca, cm, cb = s - 0.5, -2s, s + 0.5                # d/ds of the 1-D quadratic Lagrange basis
    tx = ca * mesh.X[1, a] + cm * mesh.X[1, m] + cb * mesh.X[1, b]
    ty = ca * mesh.X[2, a] + cm * mesh.X[2, m] + cb * mesh.X[2, b]
    L = hypot(tx, ty)
    (ty / L, -tx / L)
end

"""
    nodal_normals(mesh, set; mat=nothing) -> Dict{Int,NTuple{2,Float64}}

Unit outward normal at every node of the edge set: at a corner node the normalized sum of the normals of the two
adjacent quadratic edges evaluated at that corner (the bisector), at a midside node the edge normal. Outward is
out of the owning elements; on an interface restrict with `mat`, otherwise the two sides cancel (error).
"""
function nodal_normals(mesh::Mesh, set::Symbol; mat=nothing)
    acc = Dict{Int,Vector{Float64}}()
    for (e, i) in edge_elements(mesh, set; mat=mat)
        a, b, m = edge_nodes(mesh, e, i)
        for (k, s) in ((a, -1.0), (m, 0.0), (b, 1.0))
            n = edge_normal(mesh, e, i, s)
            v = get!(acc, k, zeros(2)); v[1] += n[1]; v[2] += n[2]
        end
    end
    out = Dict{Int,NTuple{2,Float64}}()
    for (k, v) in acc
        L = hypot(v[1], v[2])
        L > 1e-8 || error("nodal_normals: zero averaged normal at node $k (edges from both sides of an interface? use mat=)")
        out[k] = (v[1] / L, v[2] / L)
    end
    out
end

"Length of the quadratic edge i of element e (5-point Gauss)."
function edge_length(mesh::Mesh, e::Int, i::Int)
    a, b, m = edge_nodes(mesh, e, i)
    xg, wg = gauss1d(5)
    L = 0.0
    for (s, w) in zip(xg, wg)
        ca, cm, cb = s - 0.5, -2s, s + 0.5
        tx = ca * mesh.X[1, a] + cm * mesh.X[1, m] + cb * mesh.X[1, b]
        ty = ca * mesh.X[2, a] + cm * mesh.X[2, m] + cb * mesh.X[2, b]
        L += hypot(tx, ty) * w
    end
    L
end
