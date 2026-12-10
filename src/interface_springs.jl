# Ground-liner interface of finite stiffness (zero-thickness spring interface).
# Uses the slip-mesh topology (coincident, topologically separate soil-wall and liner-outer nodes). The interface
# traction is t = k_n (Δu·n) n + k_s (Δu·t) t with Δu = u_soil - u_liner, k_n and k_s in Pa/m (stress per unit
# relative displacement). Bonded is the limit k -> ∞; full slip without opening is k_n -> ∞, k_s = 0.
# The term is real, symmetric and frequency independent; only the skeleton displacements U are coupled, so the
# hydraulic condition of the wall (sealed or drained, on the soil nodes) is the same as for the other interfaces.

"""Validate interface stiffness (k_n, k_s) in Pa/m: k_n > 0 finite or `Inf`, k_s >= 0 finite.
k_n = Inf is applied exactly as the nodal normal tie of the slip interface, with the tangential spring k_s only
(no normal penalty): a very large finite k_n acts as a penalty and degrades the conditioning of the undrained
(incompressible) system."""
function check_interface_stiffness(k)
    k isa Tuple{Real,Real} || throw(ArgumentError("interface_stiffness must be a tuple (k_n, k_s) in Pa/m"))
    kn, ks = k
    !isnan(kn) && kn > 0 && isfinite(ks) && ks >= 0 ||
        throw(ArgumentError("interface_stiffness needs k_n > 0 (finite or Inf) and finite k_s >= 0 (got $k)"))
    nothing
end

"True when the spring interface is rigid in the normal direction (k_n = Inf): normal tie plus tangential spring."
rigid_normal(k) = k !== nothing && isinf(k[1])

"Spring matrix for (k_n, k_s), with the normal term omitted when k_n = Inf (applied as a constraint instead)."
interface_spring_part(mesh, dm, k) = interface_spring_matrix(mesh, dm, rigid_normal(k) ? 0.0 : k[1], k[2])

"""
    interface_spring_matrix(mesh, dm, kn, ks; ngp=5)

Sparse matrix (dm.n × dm.n) of the spring interface between `mesh.sets[:wall]` (soil) and
`mesh.sets[:liner_outer]` (liner), integrated on the quadratic wall edges with `ngp` Gauss points.
"""
function interface_spring_matrix(mesh::Mesh, dm::DofMap, kn::Real, ks::Real; ngp::Int=5)
    get(mesh.info, :slip, false) || throw(ArgumentError("spring interface needs the slip mesh topology (separate liner nodes)"))
    ws, wl = mesh.sets[:wall], mesh.sets[:liner_outer]
    nj = length(ws)
    length(wl) == nj && iseven(nj) || throw(ArgumentError("wall and liner-outer node sets do not match"))
    for (s, l) in zip(ws, wl)
        norm(mesh.X[:, s] - mesh.X[:, l]) <= 1e-12 * mesh.info[:R] || throw(ArgumentError("interface nodes do not coincide"))
    end
    xg, wg = gauss1d(ngp)
    I = Int[]; J = Int[]; V = Float64[]
    for m in 1:nj÷2
        idx = (2m - 1, 2m, mod(2m, nj) + 1)
        S = [ws[i] for i in idx]; L = [wl[i] for i in idx]
        Xe = mesh.X[:, S]
        for (eta, w) in zip(xg, wg)
            N = (eta * (eta - 1) / 2, 1 - eta^2, eta * (eta + 1) / 2)
            dN = (eta - 1 / 2, -2eta, eta + 1 / 2)
            tx = sum(dN[a] * Xe[1, a] for a in 1:3); ty = sum(dN[a] * Xe[2, a] for a in 1:3)
            jac = hypot(tx, ty); tx /= jac; ty /= jac
            nx, ny = ty, -tx
            D = kn .* [nx * nx nx * ny; ny * nx ny * ny] .+ ks .* [tx * tx tx * ty; ty * tx ty * ty]
            for a in 1:3, b in 1:3, i in 1:2, j in 1:2
                v = N[a] * N[b] * D[i, j] * jac * w
                v == 0 && continue
                for (pa, sa) in ((dm.U[i, S[a]], 1.0), (dm.U[i, L[a]], -1.0)), (pb, sb) in ((dm.U[j, S[b]], 1.0), (dm.U[j, L[b]], -1.0))
                    push!(I, pa); push!(J, pb); push!(V, sa * sb * v)
                end
            end
        end
    end
    sparse(I, J, V, dm.n, dm.n)
end
