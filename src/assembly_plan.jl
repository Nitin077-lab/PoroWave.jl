# Opt-in planned assembly: allocation-free element kernels and direct CSC scatter.
#
# `AssemblyPlan(mesh, dm, mats)` stores the sparsity pattern of the raw dynamic matrix and,
# for every element-matrix entry (column-major local order, element order), the index of its
# stored nonzero. `assemble(...; plan)` then writes element contributions straight into a copy
# of the pattern. The plan depends only on the mesh connectivity, the DofMap and the dof
# classes of the materials, so one plan serves every frequency, PML and load of a mesh.
#
# Invariant: the result is bitwise identical to the original triplet assembly. Element entries
# use the same floating-point expressions as `biot_parts`/`biot_matrix`/`elastic_matrix`, and
# duplicate contributions are combined in the same element order with the first contribution
# assigned (as `sparse` does), not added to zero, so signed zeros are also preserved.
# Materials without a workspace kernel (UWQ8, ElasticQ8R, DampedBiot) use `element_matrix`.

"Shape values of one element type tabulated at the points of `gauss2d(nq)`."
struct ReferenceTable
    nn::Int
    w::Vector{Float64}
    N::Matrix{Float64}      # nn x nqp
    dN::Array{Float64,3}    # 2 x nn x nqp (xi, eta derivatives)
    Np::Matrix{Float64}     # 4 x nqp (Q1 pressure)
end
function ReferenceTable(shp::Symbol, nq::Int)
    pts = gauss2d(nq)
    nn = shp === :Q9 ? 9 : 8
    N = zeros(nn, length(pts)); dN = zeros(2, nn, length(pts)); Np = zeros(4, length(pts))
    for (q, (xi, eta, _)) in enumerate(pts)
        Nq, dNq = shape(shp, xi, eta)
        N[:, q] .= Nq; dN[:, :, q] .= dNq; Np[:, q] .= shape_q1(xi, eta)
    end
    ReferenceTable(nn, [p[3] for p in pts], N, dN, Np)
end

"Reusable element buffers for `nn`-node elements (Biot element matrices up to 4nn + 4)."
struct ElementWorkspace
    Xe::Matrix{Float64}
    dNdx::Matrix{Float64}
    dv::Vector{ComplexF64}
    Kd::Matrix{ComplexF64}
    Mn::Matrix{ComplexF64}
    Bu::Matrix{ComplexF64}
    Bw::Matrix{ComplexF64}
    Cpp::Matrix{ComplexF64}
    Mb::Matrix{ComplexF64}
    S::Matrix{ComplexF64}
end
function ElementWorkspace(nn::Int)
    nd = 2nn
    ElementWorkspace(zeros(2, nn), zeros(2, nn), zeros(ComplexF64, nd), zeros(ComplexF64, nd, nd),
        zeros(ComplexF64, nn, nn), zeros(ComplexF64, 4, nd), zeros(ComplexF64, 4, nd), zeros(ComplexF64, 4, 4),
        zeros(ComplexF64, nd, nd), zeros(ComplexF64, 2nd + 4, 2nd + 4))
end

"In-place `biot_parts` without the equal-order KvUU/KvUW/KvWW blocks (same arithmetic)."
function biot_parts!(ws::ElementWorkspace, rt::ReferenceTable, X::AbstractMatrix, lam, G, ab, n, stretch)
    nn = rt.nn; nd = 2nn
    Kd = ws.Kd; Mn = ws.Mn; Bu = ws.Bu; Bw = ws.Bw; Cpp = ws.Cpp; dv = ws.dv; dNdx = ws.dNdx
    fill!(Kd, 0); fill!(Mn, 0); fill!(Bu, 0); fill!(Bw, 0); fill!(Cpp, 0)
    @inbounds for q in eachindex(rt.w)
        J11 = J12 = J21 = J22 = 0.0
        for k in 1:nn
            J11 += rt.dN[1, k, q] * X[1, k]; J12 += rt.dN[1, k, q] * X[2, k]
            J21 += rt.dN[2, k, q] * X[1, k]; J22 += rt.dN[2, k, q] * X[2, k]
        end
        detJ = J11 * J22 - J12 * J21
        for k in 1:nn
            dNdx[1, k] = (J22 * rt.dN[1, k, q] - J12 * rt.dN[2, k, q]) / detJ
            dNdx[2, k] = (-J21 * rt.dN[1, k, q] + J11 * rt.dN[2, k, q]) / detJ
        end
        detJ > 0 || error("non-positive Jacobian $detJ in element")
        sx = sy = one(ComplexF64)
        if stretch !== nothing
            x = sum(rt.N[k, q] * X[1, k] for k in 1:nn); y = sum(rt.N[k, q] * X[2, k] for k in 1:nn)
            sx, sy = stretch(x, y)
        end
        wt = detJ * rt.w[q] * sx * sy
        for a in 1:nn
            dv[2a-1] = dNdx[1, a] / sx; dv[2a] = dNdx[2, a] / sy
        end
        for a in 1:nn, b in 1:nn
            ax, ay = dv[2a-1], dv[2a]; bx, by = dv[2b-1], dv[2b]
            Kd[2a-1, 2b-1] += ((lam + 2G) * ax * bx + G * ay * by) * wt
            Kd[2a-1, 2b] += (lam * ax * by + G * ay * bx) * wt
            Kd[2a, 2b-1] += (lam * ay * bx + G * ax * by) * wt
            Kd[2a, 2b] += ((lam + 2G) * ay * by + G * ax * bx) * wt
            Mn[a, b] += rt.N[a, q] * rt.N[b, q] * wt
        end
        for i in 1:4, j in 1:nd
            Bu[i, j] += rt.Np[i, q] * (ab - n) * dv[j] * wt
            Bw[i, j] += rt.Np[i, q] * n * dv[j] * wt
        end
        for i in 1:4, j in 1:4
            Cpp[i, j] += rt.Np[i, q] * rt.Np[j, q] * wt
        end
    end
    ws
end

"kron(Mn, I(2)) into Mb, with the same products as `blockmass` (signed zeros included)."
function blockmass!(Mb::AbstractMatrix, Mn::AbstractMatrix, nn::Int)
    o = one(ComplexF64); z = zero(ComplexF64)
    @inbounds for b in 1:nn, a in 1:nn
        v = Mn[a, b]
        Mb[2a-1, 2b-1] = v * o; Mb[2a, 2b-1] = v * z
        Mb[2a-1, 2b] = v * z; Mb[2a, 2b] = v * o
    end
    Mb
end

"""
    element_matrix!(ws, rt, X, m, omega, stretch, ps) -> nt

Writes the element matrix of `element_matrix(X, m, omega; stretch, nq, ps)` into `ws.S[1:nt, 1:nt]`.
"""
function element_matrix!(ws::ElementWorkspace, rt::ReferenceTable, X::AbstractMatrix, m::Union{Biot,EQBiot}, omega, stretch, ps)
    biot_parts!(ws, rt, X, lame(m), m.G, m.alpha, m.n, stretch)
    nn = rt.nn; nd = 2nn; w = omega
    Mb = blockmass!(ws.Mb, ws.Mn, nn); b = drag(m, w)
    muu, muw, mwu, mww = inertia_blocks(m)
    pf = pressure_free(m)
    nt = pf ? 2nd : 2nd + 4
    S = view(ws.S, 1:nt, 1:nt); fill!(S, 0)
    iu = 1:nd; iw = nd+1:2nd
    @views S[iu, iu] .= ws.Kd .- (w^2 * muu + im * w * b) .* Mb
    @views S[iu, iw] .= (im * w * b - w^2 * muw) .* Mb
    @views S[iw, iu] .= (im * w * b - w^2 * mwu) .* Mb
    @views S[iw, iw] .= -(w^2 * mww + im * w * b) .* Mb
    if !pf
        ip = 2nd+1:2nd+4
        @views S[iu, ip] .= -ps .* transpose(ws.Bu); @views S[iw, ip] .= -ps .* transpose(ws.Bw)
        @views S[ip, iu] .= -ps .* ws.Bu; @views S[ip, iw] .= -ps .* ws.Bw
        @views S[ip, ip] .= -(ps^2 * m.invM) .* ws.Cpp
    end
    nt
end
function element_matrix!(ws::ElementWorkspace, rt::ReferenceTable, X::AbstractMatrix, m::Elastic, omega, stretch, ps)
    biot_parts!(ws, rt, X, lame(m), m.G, 0.0, 0.0, stretch)
    nd = 2rt.nn
    Mb = blockmass!(ws.Mb, ws.Mn, rt.nn)
    @views ws.S[1:nd, 1:nd] .= ws.Kd .- (omega^2 * m.rho) .* Mb
    nd
end
# Other element families keep their allocating kernels; only the scatter is planned.
function element_matrix!(ws::ElementWorkspace, rt::ReferenceTable, X::AbstractMatrix, m, omega, stretch, ps)
    Se = element_matrix(X, m, omega; stretch=stretch, nq=Int(sqrt(length(rt.w))), ps=ps)
    nt = size(Se, 1)
    nt <= size(ws.S, 1) || error("element matrix of $(typeof(m)) exceeds the workspace")
    copyto!(view(ws.S, 1:nt, 1:nt), Se)
    nt
end

"""
    AssemblyPlan(mesh, dm, mats)

Sparsity pattern and element-to-nonzero scatter map of `assemble(mesh, dm, mats, omega)`, reusable
for any frequency, PML stretch, pressure scale and quadrature order on the same mesh, DofMap and
material dof classes. `assemble(mesh, dm, mats, omega; plan)` checks these before use.
Memory: one index per element-matrix entry (about 1600 per Q9 Biot element) plus the pattern.
"""
struct AssemblyPlan{Ti<:Integer}
    n::Int
    colptr::Vector{Int}
    rowval::Vector{Int}
    offset::Vector{Int}         # element e owns scatter[offset[e]:offset[e+1]-1]
    scatter::Vector{Ti}         # stored-nonzero index of each local entry (column-major, element order)
    first::BitVector            # entry is the first contribution to its nonzero (assigned, not added)
    E::Matrix{Int}              # mesh connectivity, material ids and dofs the plan was built for
    mat::Vector{Int}
    U::Matrix{Int}
    W::Matrix{Int}
    P::Vector{Int}
    classes::Vector{Tuple{Bool,Bool}}   # (isbiot, haspdofs) of each material id
    tables::Dict{Tuple{Symbol,Int},ReferenceTable}
    workspaces::Dict{Int,ElementWorkspace}
end

material_classes(mats) = [(isbiot(m), haspdofs(m)) for m in mats]

function AssemblyPlan(mesh::Mesh, dm::DofMap, mats)
    ne = size(mesh.E, 2)
    doff = Vector{Int}(undef, ne + 1); doff[1] = 1
    dofs = Int[]
    for e in 1:ne
        append!(dofs, elemdofs(dm, view(mesh.E, :, e), mats[mesh.mat[e]])); doff[e+1] = length(dofs) + 1
    end
    nt = sum(e -> (doff[e+1] - doff[e])^2, 1:ne; init=0)
    I_ = Vector{Int}(undef, nt); J_ = Vector{Int}(undef, nt)
    t = 0
    @inbounds for e in 1:ne
        d = view(dofs, doff[e]:doff[e+1]-1)
        for j in d, i in d
            t += 1; I_[t] = i; J_[t] = j
        end
    end
    # Stored value = id of the first triplet of each entry (same triplet order as `assemble`).
    A = sparse(I_, J_, collect(1:nt), dm.n, dm.n, min)
    cp = A.colptr; rv = rowvals(A); firstid = nonzeros(A)
    Ti = nnz(A) <= typemax(Int32) ? Int32 : Int
    scatter = Vector{Ti}(undef, nt); first = falses(nt)
    @inbounds for t in 1:nt
        j = J_[t]; lo = cp[j]; hi = cp[j+1] - 1
        k = lo - 1 + searchsortedfirst(view(rv, lo:hi), I_[t])
        scatter[t] = k; first[t] = firstid[k] == t
    end
    offset = Vector{Int}(undef, ne + 1); offset[1] = 1
    for e in 1:ne
        offset[e+1] = offset[e] + (doff[e+1] - doff[e])^2
    end
    AssemblyPlan{Ti}(dm.n, copy(cp), copy(rv), offset, scatter, first, copy(mesh.E), copy(mesh.mat),
        copy(dm.U), copy(dm.W), copy(dm.P), material_classes(mats), Dict{Tuple{Symbol,Int},ReferenceTable}(),
        Dict{Int,ElementWorkspace}())
end

"Throws unless `plan` was built for this mesh connectivity, DofMap and material dof classes."
function check_plan(plan::AssemblyPlan, mesh::Mesh, dm::DofMap, mats)
    plan.n == dm.n && plan.E == mesh.E && plan.mat == mesh.mat && plan.U == dm.U && plan.W == dm.W &&
        plan.P == dm.P && plan.classes == material_classes(mats) ||
        throw(ArgumentError("AssemblyPlan does not match this mesh, DofMap or material dof classes; build a new plan"))
    plan
end

"Empty matrix with the plan's sparsity pattern."
pattern_matrix(plan::AssemblyPlan) = SparseMatrixCSC(plan.n, plan.n, copy(plan.colptr), copy(plan.rowval),
    zeros(ComplexF64, length(plan.rowval)))

"""
    assemble!(A, plan, mesh, dm, mats, omega; pml=nothing, ps=1.0, nq=3) -> A

Overwrites the values of `A` (pattern from `pattern_matrix(plan)`) with the raw dynamic matrix.
"""
function assemble!(A::SparseMatrixCSC{ComplexF64,Int}, plan::AssemblyPlan, mesh::Mesh, dm::DofMap, mats, omega;
                   pml=nothing, ps=1.0, nq=3)
    check_plan(plan, mesh, dm, mats)
    A.colptr == plan.colptr && rowvals(A) == plan.rowval ||
        throw(ArgumentError("matrix pattern differs from the AssemblyPlan pattern"))
    nn = size(mesh.E, 1)
    rt = get!(() -> ReferenceTable(nn == 8 ? :Q8 : :Q9, nq), plan.tables, (nn == 8 ? :Q8 : :Q9, nq))
    ws = get!(() -> ElementWorkspace(nn), plan.workspaces, nn)
    planned_scatter!(nonzeros(A), plan, mesh, mats, omega, pml, ps, rt, ws)
    A
end

function planned_scatter!(nz::Vector{ComplexF64}, plan::AssemblyPlan, mesh::Mesh, mats, omega, pml, ps,
                          rt::ReferenceTable, ws::ElementWorkspace)
    Xe = ws.Xe; S = ws.S; scatter = plan.scatter; first = plan.first
    @inbounds for e in axes(mesh.E, 2)
        for k in axes(mesh.E, 1), r in 1:2
            Xe[r, k] = mesh.X[r, mesh.E[k, e]]
        end
        st = mesh.region[e] === :pml ? pml : nothing
        nt = element_matrix!(ws, rt, Xe, mats[mesh.mat[e]], omega, st, ps)   # one dispatch per element
        o = plan.offset[e] - 1
        nt * nt == plan.offset[e+1] - plan.offset[e] || error("element $e matrix size differs from the plan")
        for j in 1:nt, i in 1:nt
            o += 1; s = scatter[o]
            nz[s] = first[o] ? S[i, j] : nz[s] + S[i, j]
        end
    end
    nz
end
