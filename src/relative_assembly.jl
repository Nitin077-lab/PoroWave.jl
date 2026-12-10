# Assembly in relative-flow unknowns (work package 13 of planning/ROBUST_SOLVER_PLAN_20261113.md).
#
# The default element matrix is written in the solid and fluid displacements U and W. The viscous drag enters all four
# U/W blocks as +-i w bD M. In ground of low conductivity (clay, kD <= 1e-10 m/s) these terms are 1e8 to 1e12 times
# the stiffness. Measured (gate G77): with an elastic skeleton nothing is lost, because the drag is imaginary and the
# stiffness real; with hysteretic damping or inside the boundary zone the two share a number and the U-U block keeps
# 8 to 9 digits at kD = 1e-12 m/s. The solid displacement and the pore pressure of the default assembly stay at
# round-off down to kD = 1e-12 m/s. What the default unknowns cannot hold is the relative flow W - U, a difference
# of two nearly equal stored numbers, and the worst-case bound of the forward error grows with the drag.
#
# Here the element matrix is formed directly in U, w = W - U and p. With W = w + U (congruence S' = Q^T S Q, done
# analytically, block by block):
#     S'_UU = Kd - w^2 (muu + muw + mwu + mww) Mb        (the drag cancels exactly: total-density inertia)
#     S'_Uw = -w^2 (muw + mww) Mb,   S'_wU = -w^2 (mwu + mww) Mb
#     S'_ww = -(w^2 mww + i w bD) Mb                      (the only block that carries the drag)
#     S'_Up = -ps (Bu + Bw)^T,  S'_wp = -ps Bw^T,  S'_pp = -ps^2 invM Cpp   (and the transposes)
# The raw vector keeps its numbering; the W slots hold w. Constraints written for (U, W) are transformed exactly
# (entries 0, +-1 and direction cosines), the DRM load is formed with the same element matrices and the incident
# relative flow, and the system is solved by `solve_constrained`. The result is returned in U, W and, separately,
# in U, w, p, because W - U formed from the stored U and W cannot be more accurate than eps max|U|.

"Element matrix of a Biot (or equivalent-linear Biot) element in the unknowns U, w = W - U, p."
function biot_matrix_relative(X::AbstractMatrix, m::Union{Biot,EQBiot}, omega; stretch=nothing, nq=3, ps=1.0, shp=nothing)
    P = biot_parts(X, lame(m), m.G, m.alpha, m.n; stretch=stretch, nq=nq, shp=shp)
    nn = size(X, 2); nd = 2nn
    Mb = blockmass(P.Mn); w = omega; b = drag(m, w)
    muu, muw, mwu, mww = inertia_blocks(m)
    pf = pressure_free(m)
    nt = pf ? 2nd : 2nd + 4
    S = zeros(ComplexF64, nt, nt)
    iu = 1:nd; iw = nd+1:2nd
    S[iu, iu] .= P.Kd .- (w^2 * (muu + muw + mwu + mww)) .* Mb
    S[iu, iw] .= (-w^2 * (muw + mww)) .* Mb
    S[iw, iu] .= (-w^2 * (mwu + mww)) .* Mb
    S[iw, iw] .= -(w^2 * mww + im * w * b) .* Mb
    if !pf
        ip = 2nd+1:2nd+4
        Bt = P.Bu .+ P.Bw
        S[iu, ip] .= -ps .* transpose(Bt); S[iw, ip] .= -ps .* transpose(P.Bw)
        S[ip, iu] .= -ps .* Bt; S[ip, iw] .= -ps .* P.Bw
        S[ip, ip] .= -(ps^2 * m.invM) .* P.Cpp
    end
    S
end

"Element matrix in relative-flow unknowns; single-phase elements are unchanged. Other element families are refused."
function element_matrix_relative(X::AbstractMatrix, m, omega; stretch=nothing, nq=3, ps=1.0)
    (m isa Biot || m isa EQBiot) && return biot_matrix_relative(X, m, omega; stretch=stretch, nq=nq, ps=ps, shp=autoshp(X))
    m isa Elastic && return elastic_matrix(X, m, omega; stretch=stretch, nq=nq, shp=autoshp(X))
    throw(ArgumentError("Assembly in relative-flow unknowns supports Biot, equivalent-linear Biot and Elastic elements, not $(typeof(m))"))
end

"Raw dynamic matrix in the unknowns U, w = W - U, p (same numbering as `assemble`; the W slots hold w)."
function assemble_relative(mesh::Mesh, dm::DofMap, mats, omega; pml=nothing, ps=1.0, nq=3)
    I_ = Int[]; J_ = Int[]; V_ = ComplexF64[]
    ne = size(mesh.E, 2)
    sizehint!(I_, 1600ne); sizehint!(J_, 1600ne); sizehint!(V_, 1600ne)
    for e in 1:ne
        nodes = view(mesh.E, :, e)
        m = mats[mesh.mat[e]]
        st = mesh.region[e] === :pml ? pml : nothing
        Se = element_matrix_relative(mesh.X[:, nodes], m, omega; stretch=st, nq=nq, ps=ps)
        d = elemdofs(dm, nodes, m)
        @inbounds for j in eachindex(d), i in eachindex(d)
            push!(I_, d[i]); push!(J_, d[j]); push!(V_, Se[i, j])
        end
    end
    sparse(I_, J_, V_, dm.n, dm.n)
end

"Relative flow W - U of an incident field: the field's own relative part when it has one, else the difference."
incident_relative(f) = hasproperty(f, :relative) ? f.relative : f.W .- f.U

"DRM load in relative-flow unknowns: the layer element matrices and the incident (U, W - U, p) at the layer nodes."
function drm_force_relative(mesh::Mesh, dm::DofMap, mats, omega, inc; ps=1.0, nq=3)
    Nn = size(mesh.X, 2)
    inint = falses(Nn)
    for e in axes(mesh.E, 2)
        mesh.region[e] === :interior && (inint[mesh.E[:, e]] .= true)
    end
    f = zeros(ComplexF64, dm.n); u0 = zeros(ComplexF64, dm.n)
    for k in unique(vec(mesh.E[:, mesh.region.==:layer]))
        fl = field(inc, mesh.X[1, k], mesh.X[2, k])
        u0[dm.U[1, k]] = fl.U[1]; u0[dm.U[2, k]] = fl.U[2]
        if dm.W[1, k] > 0
            r = incident_relative(fl)
            u0[dm.W[1, k]] = r[1]; u0[dm.W[2, k]] = r[2]
        end
        dm.P[k] > 0 && (u0[dm.P[k]] = fl.p / ps)
    end
    for e in axes(mesh.E, 2)
        mesh.region[e] === :layer || continue
        nodes = mesh.E[:, e]
        m = mats[mesh.mat[e]]
        Se = element_matrix_relative(mesh.X[:, nodes], m, omega; nq=nq, ps=ps)
        d = elemdofs(dm, nodes, m)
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

"E with x = (I + E) x': W = w + U for every (W dof, U dof) pair."
relative_shift(n::Int, pairs) = sparse([w for (w, _) in pairs], [u for (_, u) in pairs], ones(length(pairs)), n, n)

"""
    solve_relative_assembled(Arel, frel, T, g, pairs; kw...) -> (x, nred, xrel)

Solve the system assembled in relative-flow unknowns, `Arel xrel = frel`, subject to the constraints x = T y + g
written for the absolute unknowns. `x` is the solution in U, W, p; `xrel` the same solution in U, w = W - U, p
(use it for the relative flow). Keywords and acceptance as `solve_constrained`; the backward error and the optional
forward-error estimate refer to the relative system.
"""
function solve_relative_assembled(Arel, frel, T, g, pairs; certify=nothing, kw...)
    n = size(T, 1)
    E = relative_shift(n, pairs)
    Qred = relative_transform(T, pairs)
    T2 = dropzeros!((I - E) * T * Qred)              # exact: entries 0, +-1 and the direction cosines of T
    g2 = g .- E * g
    cert = certify === nothing ? nothing : (; classes=certify.classes, pairs=nothing, relative_raw=true)
    xrel, nred = solve_constrained(Arel, frel, T2, g2; certify=cert, kw...)
    xrel .+ E * xrel, nred, xrel
end
