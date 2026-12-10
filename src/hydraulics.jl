# Partially permeable (leaky) lining: Robin hydraulic condition at the soil-lining interface.
#
# Darcy flow through a lining of thickness t_l and permeability (hydraulic conductivity) k_l to atmospheric
# pressure inside the opening. With the soil outward normal n (pointing from the ground into the opening), the
# Darcy flux q = n_por (dW/dt - dU/dt) and the time factor exp(-i w t),
#     q.n = -i w n_por (W - U).n = kappa p ,   kappa = k_l / (rho_f g t_l) = chi / (rho_f g) ,   chi = k_l / t_l ,
# so a positive (compressive) pore pressure drives flow out of the ground into the opening.
# Hydraulic flexibility number: Lambda = chi R / kD (kD = soil Darcy conductivity). Lambda -> 0 is the impermeable
# wall (W - U).n = 0, Lambda -> Inf the free-draining wall p = 0.
#
# Weak form (see element.jl). The boundary terms of the solid and fluid momentum equations are
#     <v, (s'' - (aB - n_por) p I) n> + <w, -n_por p n> = <v, s n> - <(w - v).n, n_por p_b>,
# i.e. the total traction acts on v and the boundary fluid pressure p_b on the relative test motion. The
# impermeable wall constrains (W - U).n = 0 (and its test functions), the free-draining wall has p_b = 0. At a
# leaky wall p_b follows from the Robin law, p_b = -i w n_por (W - U).n / kappa, and moving the term to the left:
#     + <(w - v).n, c (W - U).n>_wall ,   c = -i w n_por^2 / kappa = -i w n_por^2 rho_f g / chi .
# c = -i w C_b with C_b = n_por^2 rho_f g / chi > 0: a dissipative boundary dashpot on the relative normal fluid
# motion that keeps the dynamic matrix complex symmetric. The total traction (liner coupling) and the pore
# pressure field p are unchanged; the wall p dofs and the relative normal motion stay free.

"Hydraulic flexibility number Lambda = (k_l/t_l) R / kD of a leaky lining."
hydraulic_flexibility(leakance, R, kD) = leakance * R / kD
"Lining leakance chi = k_l/t_l [1/s] giving the hydraulic flexibility Lambda at radius R in soil of conductivity kD."
leakance_from_flexibility(Lambda, R, kD) = Lambda * kD / R

function check_leakance(chi)
    chi isa Real && isfinite(chi) && chi > 0 ||
        throw(ArgumentError("Leaky wall needs a finite positive leakance k_l/t_l [1/s] (use the impermeable :sealed or free-draining :drained option for the limits)"))
    Float64(chi)
end

"Robin coefficient c = -i w n^2 rho_f g / chi of the leaky wall (traction per unit relative normal displacement)."
leaky_coefficient(m::Biot, omega, chi) = -im * omega * m.n^2 * m.rho_f * m.g / check_leakance(chi)

"""
    leaky_wall_matrix(mesh, dm, mats, omega, set, leakance; mat=1, ngp=4)

Sparse dm.n x dm.n matrix of the leaky-wall term c <(w - v).n, (W - U).n> on the edge set `set`, integrated with
`ngp`-point Gauss on the curved quadratic edges of the soil elements (material id `mat`) with the geometric edge
normal. Add it to the assembled dynamic matrix. The orientation of n cancels in the product.
"""
function leaky_wall_matrix(mesh::Mesh, dm::DofMap, mats, omega, set::Symbol, leakance; mat=1, ngp=4)
    m = mats[mat]
    m isa Biot && !pressure_free(m) || throw(ArgumentError("Leaky wall needs a Biot soil with finite M"))
    c = leaky_coefficient(m, omega, leakance)
    edges = edge_elements(mesh, set; mat=mat)
    isempty(edges) && throw(ArgumentError("Leaky wall set $set has no soil edges"))
    xg, wg = gauss1d(ngp)
    I_ = Int[]; J_ = Int[]; V_ = ComplexF64[]
    for (e, i) in edges
        a, b, mid = edge_nodes(mesh, e, i)
        nodes = (a, mid, b)
        all(k -> dm.W[1, k] > 0 && dm.W[2, k] > 0, nodes) || throw(ArgumentError("Leaky wall node without fluid dofs"))
        Ke = zeros(ComplexF64, 6, 6)    # local order: (x, y) of nodes a, mid, b
        for (s, w) in zip(xg, wg)
            N = (s * (s - 1) / 2, 1 - s^2, s * (s + 1) / 2)
            dN = (s - 0.5, -2s, s + 0.5)
            tx = sum(dN[k] * mesh.X[1, nodes[k]] for k in 1:3); ty = sum(dN[k] * mesh.X[2, nodes[k]] for k in 1:3)
            ds = hypot(tx, ty); nx, ny = ty / ds, -tx / ds
            nv = (nx, ny)
            for p in 1:3, q in 1:3, r in 1:2, t in 1:2
                Ke[2p-2+r, 2q-2+t] += c * N[p] * N[q] * nv[r] * nv[t] * ds * w
            end
        end
        dW = [dm.W[r, k] for k in nodes for r in 1:2]; dU = [dm.U[r, k] for k in nodes for r in 1:2]
        for p in 1:6, q in 1:6
            v = Ke[p, q]
            push!(I_, dW[p]); push!(J_, dW[q]); push!(V_, v)
            push!(I_, dW[p]); push!(J_, dU[q]); push!(V_, -v)
            push!(I_, dU[p]); push!(J_, dW[q]); push!(V_, -v)
            push!(I_, dU[p]); push!(J_, dU[q]); push!(V_, v)
        end
    end
    sparse(I_, J_, V_, dm.n, dm.n)
end

"Darcy flux out of the ground q.n = -i w n (W - U).n and the Robin pressure p_b = q.n/kappa at the wall trace rows
of geometry_boundary_trace (relative_normal uses the soil outward normal)."
function leaky_wall_flux(m::Biot, omega, leakance, relative_normal)
    q = -im * omega * m.n * relative_normal
    (; flux=q, robin_pressure=q * m.rho_f * m.g / check_leakance(leakance))
end
