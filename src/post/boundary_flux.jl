# Variationally consistent fluid flux through a free-draining boundary (p prescribed on the Q1 nodes).
#
# The storage law p/M + alpha div U + div w = 0 (w = n (W - U), uniform n) tested with the Q1 hat q_a and integrated by
# parts gives  int_Gamma q_a w.n = int_Omega [grad q_a . w - q_a (p/M + alpha div U)].  At a node where p is prescribed
# the discrete storage row is not enforced; its residual
#     r_a = int_Omega q_a [p_h/M + (alpha - n) div U_h + n div W_h]  = -(A x - f)_a / ps   (reaction of the row)
# is the defect of the trace flux. The consistent nodal flux is
#     Q_a = int_Gamma q_a w_h.n - r_a = int_Omega [grad q_a . w_h - q_a (p_h/M + alpha div U_h)],
# which uses p_h and div U_h (accurate) instead of the trace of W_h (limited by the Q1 pressure gradient). Summed over
# the boundary nodes it reproduces the discrete global mass balance. Unstretched (non-PML) soil elements only.

"""
    consistent_boundary_flux(mesh, dm, mats, x; set, ps=1.0, nq=3, nqb=5) -> NamedTuple

Per Q1 node of node set `set` (ordered as `mesh.sets[set]`, nodes without a pressure dof skipped):
`trace` = int_Gamma q_a w_h.n ds (n outward from the soil, w_h = n(W_h - U_h), Q9 trace), `residual` = r_a,
`flux` = trace - residual (consistent), `domain` = the domain-integral form (identity check, equals `flux`),
`length` = int_Gamma q_a ds (to convert to a nodal flux density), and the totals `Q_trace`, `Q_consistent`.
Fluxes are relative fluid displacements (multiply by -i omega for a rate). The prescribed-pressure rows are not
needed explicitly: the residual is evaluated element by element from the solution with the assembly rule (nq = 3
by default, so that it equals the reaction of the assembled row to round-off); the boundary trace uses nqb points.
"""
function consistent_boundary_flux(mesh::Mesh, dm::DofMap, mats, x::AbstractVector; set::Symbol, ps=1.0, nq::Int=3, nqb::Int=5)
    nodes = [k for k in mesh.sets[set] if dm.P[k] > 0]
    idx = Dict(k => i for (i, k) in enumerate(nodes))
    nn = length(nodes)
    trace = zeros(ComplexF64, nn); res = zeros(ComplexF64, nn); dom = zeros(ComplexF64, nn); len = zeros(nn)
    for e in axes(mesh.E, 2)
        m = mats[mesh.mat[e]]
        (m isa Biot && !pressure_free(m)) || continue
        corners = view(mesh.E, 1:4, e)
        any(k -> haskey(idx, k), corners) || continue
        mesh.region[e] === :pml && throw(ArgumentError("consistent_boundary_flux: stretched element $e in the support"))
        Xe = mesh.X[:, mesh.E[:, e]]
        ue = x[elemdofs(dm, view(mesh.E, :, e), m)]
        shp = autoshp(Xe)
        for (xi, eta, w) in gauss2d(nq)
            f = biot_point(Xe, m, ue, xi, eta; ps=ps)
            _, dN = shape(shp, xi, eta)
            J11 = J12 = J21 = J22 = 0.0
            for k in axes(Xe, 2)
                J11 += dN[1, k] * Xe[1, k]; J12 += dN[1, k] * Xe[2, k]
                J21 += dN[2, k] * Xe[1, k]; J22 += dN[2, k] * Xe[2, k]
            end
            detJ = J11 * J22 - J12 * J21
            wt = w * detJ
            Nq = shape_q1(xi, eta)
            divU = f.gU[1, 1] + f.gU[2, 2]
            wr = m.n .* (f.W .- f.U)
            stor = f.p * m.invM + (m.alpha - m.n) * divU + m.n * f.divW
            src = f.p * m.invM + m.alpha * divU
            for c in 1:4
                i = get(idx, corners[c], 0)
                i == 0 && continue
                dq1 = 0.25 * REF_XI[c] * (1 + REF_ETA[c] * eta); dq2 = 0.25 * REF_ETA[c] * (1 + REF_XI[c] * xi)
                gx = (J22 * dq1 - J12 * dq2) / detJ; gy = (-J21 * dq1 + J11 * dq2) / detJ
                res[i] += Nq[c] * stor * wt
                dom[i] += (gx * wr[1] + gy * wr[2] - Nq[c] * src) * wt
            end
        end
    end
    # boundary trace on the soil edges of the set
    xg, wg = gauss1d(nqb)
    for (e, i) in edge_elements(mesh, set)
        m = mats[mesh.mat[e]]
        (m isa Biot && !pressure_free(m)) || continue
        Xe = mesh.X[:, mesh.E[:, e]]
        ue = x[elemdofs(dm, view(mesh.E, :, e), m)]
        a, b, mid = edge_nodes(mesh, e, i)
        for (s, w) in zip(xg, wg)
            xi, eta = i == 1 ? (s, -1.0) : i == 2 ? (1.0, s) : i == 3 ? (-s, 1.0) : (-1.0, -s)
            ca, cm, cb = s - 0.5, -2s, s + 0.5
            tx = ca * mesh.X[1, a] + cm * mesh.X[1, mid] + cb * mesh.X[1, b]
            ty = ca * mesh.X[2, a] + cm * mesh.X[2, mid] + cb * mesh.X[2, b]
            ds = hypot(tx, ty) * w
            nx, ny = ty / hypot(tx, ty), -tx / hypot(tx, ty)
            f = biot_point(Xe, m, ue, xi, eta; ps=ps)
            wn = m.n * ((f.W[1] - f.U[1]) * nx + (f.W[2] - f.U[2]) * ny)
            Nq = shape_q1(xi, eta)
            for c in 1:4
                j = get(idx, mesh.E[c, e], 0)
                j == 0 && continue
                trace[j] += Nq[c] * wn * ds
                len[j] += Nq[c] * ds
            end
        end
    end
    flux = trace .- res
    (; nodes, trace, residual=res, flux, domain=dom, length=len, Q_trace=sum(trace), Q_consistent=sum(flux))
end
