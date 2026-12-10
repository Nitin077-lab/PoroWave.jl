# Domain Reduction Method (Bielak et al. 2003) in the frequency domain.
# Interior elements (region :interior) carry the total field, the one-element layer (:layer)
# and everything outside carry the scattered field. With b = nodes shared by interior and layer
# elements and e = the other layer nodes, the effective forces are
#     P_b = - S^L_be u0_e ,   P_e = + S^L_eb u0_b     (S^L: layer element matrices only),
# applied to all dofs of the layer (U, W and the scaled p of the mixed formulation).

"Incident nodal value vector (raw dofs) of the free field at the given nodes."
function nodal_incident!(u0::Vector{ComplexF64}, mesh::Mesh, dm::DofMap, nodes, inc; ps=1.0)
    for k in nodes
        f = field(inc, mesh.X[1, k], mesh.X[2, k])
        u0[dm.U[1, k]] = f.U[1]; u0[dm.U[2, k]] = f.U[2]
        if dm.W[1, k] > 0
            u0[dm.W[1, k]] = f.W[1]; u0[dm.W[2, k]] = f.W[2]
        end
        dm.P[k] > 0 && (u0[dm.P[k]] = f.p / ps)
    end
    u0
end

function drm_force(mesh::Mesh, dm::DofMap, mats, omega, inc; ps=1.0, nq=3)
    Nn = size(mesh.X, 2)
    inint = falses(Nn)
    for e in axes(mesh.E, 2)
        mesh.region[e] === :interior && (inint[mesh.E[:, e]] .= true)
    end
    f = zeros(ComplexF64, dm.n)
    layer_nodes = unique(vec(mesh.E[:, mesh.region.==:layer]))
    u0 = zeros(ComplexF64, dm.n)
    nodal_incident!(u0, mesh, dm, layer_nodes, inc; ps=ps)
    for e in axes(mesh.E, 2)
        mesh.region[e] === :layer || continue
        nodes = mesh.E[:, e]
        m = mats[mesh.mat[e]]
        Se = element_matrix(mesh.X[:, nodes], m, omega; nq=nq, ps=ps)
        d = elemdofs(dm, nodes, m)
        # node of each local dof
        nl = Int[]
        for k in nodes; push!(nl, k, k); end
        if isbiot(m)
            for k in nodes; push!(nl, k, k); end
            haspdofs(m) && append!(nl, nodes[1:4])
        end
        isbd = [inint[k] for k in nl]
        ib = findall(isbd); ie = findall(.!isbd)
        (isempty(ib) || isempty(ie)) && continue
        fb = -Se[ib, ie] * u0[d[ie]]
        fe = Se[ie, ib] * u0[d[ib]]
        for (j, i) in enumerate(ib); f[d[i]] += fb[j]; end
        for (j, i) in enumerate(ie); f[d[i]] += fe[j]; end
    end
    f, inint
end
