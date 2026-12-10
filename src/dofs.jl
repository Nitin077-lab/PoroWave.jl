# Degrees of freedom, constraints (Dirichlet and nodal normal-only sealed condition) and assembly.

struct DofMap
    U::Matrix{Int}      # 2 x Nn
    W::Matrix{Int}      # 2 x Nn (0 = none)
    P::Vector{Int}      # Nn (0 = none)
    n::Int
end

"Dof numbers of the 2.5-D model (src/oblique): U and W 3 x Nn (row 3 = hatted axial component), p per corner node."
struct DofMap25
    U::Matrix{Int}
    W::Matrix{Int}
    P::Vector{Int}
    n::Int
end

"Number dofs node by node: Ux, Uy (all nodes), Wx, Wy (nodes of Biot elements), p (corner
nodes of Biot elements with pressure)."
function build_dofs(mesh::Mesh, mats)
    Nn = size(mesh.X, 2)
    isb = falses(Nn); isp = falses(Nn)
    for e in axes(mesh.E, 2)
        m = mats[mesh.mat[e]]
        if isbiot(m)
            isb[mesh.E[:, e]] .= true
            haspdofs(m) && (isp[mesh.E[1:4, e]] .= true)
        end
    end
    U = zeros(Int, 2, Nn); W = zeros(Int, 2, Nn); P = zeros(Int, Nn)
    c = 0
    for k in 1:Nn
        U[1, k] = (c += 1); U[2, k] = (c += 1)
        if isb[k]
            W[1, k] = (c += 1); W[2, k] = (c += 1)
        end
        isp[k] && (P[k] = (c += 1))
    end
    DofMap(U, W, P, c)
end

function elemdofs(dm::DofMap, nodes::AbstractVector{Int}, m)
    d = Int[]
    for k in nodes; push!(d, dm.U[1, k], dm.U[2, k]); end
    if isbiot(m)
        for k in nodes; push!(d, dm.W[1, k], dm.W[2, k]); end
        if haspdofs(m)
            for k in nodes[1:4]; push!(d, dm.P[k]); end
        end
    end
    d
end

mutable struct Constraints
    fixed::Dict{Int,ComplexF64}
    sealed::Vector{Tuple{Int,Float64,Float64}}   # node, nx, ny : (W - U).n = 0 at the node
    slip::Vector{Tuple{Int,Int,Float64,Float64}} # liner node, soil node, nx, ny : U_l = (U_s.n) n + ut t (bilateral full slip)
    mpc::Vector{Tuple{Int,Vector{Tuple{Int,Float64}}}}   # general: raw dof d = sum c_j x_j (x_j independent or fixed)
end
Constraints() = Constraints(Dict{Int,ComplexF64}(), Tuple{Int,Float64,Float64}[], Tuple{Int,Int,Float64,Float64}[],
                            Tuple{Int,Vector{Tuple{Int,Float64}}}[])
function fix!(c::Constraints, dof::Int, v=0.0im)
    dof == 0 && return c # absent field at a material-specific node
    dof > 0 && isfinite(v) || throw(ArgumentError("invalid prescribed dof/value"))
    if haskey(c.fixed, dof) && !isapprox(c.fixed[dof], v; rtol=1e-13, atol=0)
        throw(ArgumentError("conflicting prescribed values at dof $dof"))
    end
    c.fixed[dof] = v
    c
end
function fixnode!(c::Constraints, dm::DofMap, k::Int, vals=nothing; U=true, W=true, P=false)
    U && for i in 1:2; fix!(c, dm.U[i, k], vals === nothing ? 0.0im : vals.U[i]); end
    W && for i in 1:2; fix!(c, dm.W[i, k], vals === nothing ? 0.0im : vals.W[i]); end
    P && fix!(c, dm.P[k], vals === nothing ? 0.0im : vals.P)
    c
end
seal!(c::Constraints, k::Int, nx, ny) = push!(c.sealed, (k, nx, ny))
"Bilateral full slip between a liner node kl and the coincident soil node ks with outward (soil-side) normal n:
normal displacement continuity, free tangential slip (zero shear traction), no opening."
slip!(c::Constraints, kl::Int, ks::Int, nx, ny) = push!(c.slip, (kl, ks, nx, ny))
mpc!(c::Constraints, d::Int, terms) = push!(c.mpc, (d, collect(terms)))

"""
Transformation x = T*y + g by sparse scalar constraint elimination.
Fixed components, sealed normals, slip normals and chained MPCs are simultaneous
relations. Redundancy is allowed; inconsistent relations raise an error. No relation
is silently dropped because its preferred slave is already constrained.
"""
function transformation(dm::Union{DofMap,DofMap25}, c::Constraints; tol=1e-13)
    n = dm.n
    rows = Vector{Tuple{Vector{Tuple{Int,Float64}},ComplexF64}}()
    for d in sort!(collect(keys(c.fixed)))
        push!(rows, ([(d, 1.0)], c.fixed[d]))
    end
    function normal(nx, ny)
        r = hypot(nx, ny)
        isfinite(r) && r > 0 || throw(ArgumentError("normal must be finite and nonzero"))
        nx/r, ny/r
    end
    for (k, nx, ny) in c.sealed
        nx, ny = normal(nx, ny)
        all(dm.W[:, k] .> 0) || throw(ArgumentError("sealed node $k has no fluid dofs"))
        push!(rows, ([(dm.W[1,k],nx), (dm.W[2,k],ny),
                      (dm.U[1,k],-nx), (dm.U[2,k],-ny)], 0im))
    end
    for (kl, ks, nx, ny) in c.slip
        nx, ny = normal(nx, ny)
        push!(rows, ([(dm.U[1,kl],nx), (dm.U[2,kl],ny),
                      (dm.U[1,ks],-nx), (dm.U[2,ks],-ny)], 0im))
    end
    for (d, terms) in c.mpc
        push!(rows, (vcat([(d,1.0)], [(j,-cf) for (j,cf) in terms]), 0im))
    end
    pivots = Int[]
    relations = Dict{Int,Dict{Int,Float64}}()
    offsets = Dict{Int,ComplexF64}()
    for (terms, rhs0) in rows
        row = Dict{Int,Float64}()
        for (d,v) in terms
            1 <= d <= n && isfinite(v) || throw(ArgumentError("invalid constraint term"))
            row[d] = get(row,d,0.0) + v
        end
        scale = maximum(abs, values(row); init=0.0)
        scale > 0 || (iszero(rhs0) ? continue : error("inconsistent empty constraint"))
        for d in keys(row); row[d] /= scale; end
        rhs = rhs0 / scale
        rhs_scale = abs(rhs)
        for p in pivots
            v = pop!(row,p,0.0)
            iszero(v) && continue
            rhs -= v * offsets[p]
            rhs_scale += abs(v * offsets[p])
            for (d,a) in relations[p]; row[d] = get(row,d,0.0) + v*a; end
        end
        filter!(kv -> abs(last(kv)) > tol, row)
        if isempty(row)
            abs(rhs) <= tol * max(rhs_scale, floatmin(Float64)) || error("inconsistent constraint (residual $rhs)")
            continue
        end
        # Prefer the declared slave if well conditioned, otherwise the largest coefficient.
        candidates = sort!(collect(keys(row)))
        p = candidates[argmax([abs(row[d]) for d in candidates])]
        preferred = first(terms)[1]
        if haskey(row,preferred) && abs(row[preferred]) >= 0.5abs(row[p]); p = preferred; end
        v = pop!(row,p)
        relations[p] = Dict(d => -a/v for (d,a) in row)
        offsets[p] = rhs/v
        push!(pivots,p)
    end
    free = [d for d in 1:n if !haskey(relations,d)]
    expressions = Dict(d => Dict(j=>1.0) for (j,d) in enumerate(free))
    g = zeros(ComplexF64,n)
    for p in reverse(pivots)
        expr = Dict{Int,Float64}(); g[p] = offsets[p]
        for (d,a) in relations[p]
            g[p] += a*g[d]
            for (j,v) in expressions[d]; expr[j] = get(expr,j,0.0) + a*v; end
        end
        expressions[p] = expr
    end
    ii = Int[]; jj = Int[]; vv = Float64[]
    for d in 1:n, (j,v) in expressions[d]
        iszero(v) && continue
        push!(ii,d); push!(jj,j); push!(vv,v)
    end
    sparse(ii,jj,vv,n,length(free)), g
end

"Gauss order (per direction) of the elements of the absorbing layers in `assemble` (default 3, the order of all other
elements). The stretch s(d) varies strongly across these elements at low frequency; revision R1 study (Dec 2026)."
const PML_NQ = Ref(3)

"""Assemble the raw dynamic matrix. mats: material per id; pml: stretch function or nothing.
`plan=AssemblyPlan(mesh, dm, mats)` opts into the allocation-free planned assembly (bitwise identical)."""
function assemble(mesh::Mesh, dm::DofMap, mats, omega; pml=nothing, ps=1.0, nq=3, plan=nothing)
    plan === nothing || PML_NQ[] <= nq ||
        throw(ArgumentError("planned assembly uses one quadrature order for all elements; PML_NQ > nq needs plan = nothing"))
    plan === nothing || return assemble!(pattern_matrix(plan), plan, mesh, dm, mats, omega; pml, ps, nq)
    I_ = Int[]; J_ = Int[]; V_ = ComplexF64[]
    ne = size(mesh.E, 2)
    sizehint!(I_, 1600ne); sizehint!(J_, 1600ne); sizehint!(V_, 1600ne)
    for e in 1:ne
        nodes = view(mesh.E, :, e)
        Xe = mesh.X[:, nodes]
        m = mats[mesh.mat[e]]
        st = mesh.region[e] === :pml ? pml : nothing
        Se = element_matrix(Xe, m, omega; stretch=st, nq=(st === nothing ? nq : max(nq, PML_NQ[])), ps=ps)
        d = elemdofs(dm, nodes, m)
        @inbounds for j in eachindex(d), i in eachindex(d)
            push!(I_, d[i]); push!(J_, d[j]); push!(V_, Se[i, j])
        end
    end
    sparse(I_, J_, V_, dm.n, dm.n)
end

"Compensated sparse residual b-A*y, including FMA product roundoff (Float64/ComplexF64)."
function accurate_residual(A::SparseMatrixCSC, y, b)
    hi = ComplexF64.(b); lo = zeros(ComplexF64,length(b))
    function add(a, e, x)
        s = a+x; z = s-a
        s, e + ((a-(s-z))+(x-z))
    end
    for j in axes(A,2), k in nzrange(A,j)
        i = rowvals(A)[k]; a = nonzeros(A)[k]; v = y[j]
        hr, lr = real(hi[i]), real(lo[i]); hi_, li = imag(hi[i]), imag(lo[i])
        for (u,w,sign) in ((real(a),real(v),-1.0),(imag(a),imag(v),1.0))
            p = u*w; hr,lr = add(hr,lr,sign*p); lr += sign*fma(u,w,-p)
        end
        for (u,w) in ((real(a),imag(v)),(imag(a),real(v)))
            p = u*w; hi_,li = add(hi_,li,-p); li -= fma(u,w,-p)
        end
        hi[i] = complex(hr,hi_); lo[i] = complex(lr,li)
    end
    hi .+ lo
end

"(W dof, U dof) pairs of all nodes and directions that carry a fluid displacement; input of `solve_constrained`."
relative_pairs(dm::DofMap) = [(dm.W[i, k], dm.U[i, k]) for k in axes(dm.U, 2) for i in 1:2 if dm.W[i, k] > 0]

"Q with y = Q y': y'_W = y_W - y_U for the pairs whose two dofs are each a free reduced unknown (a unit column of T)."
function relative_transform(T::SparseMatrixCSC, pairs)
    col = Dict{Int,Int}()
    for j in 1:size(T, 2)
        rz = nzrange(T, j)
        length(rz) == 1 && nonzeros(T)[first(rz)] == 1 && (col[rowvals(T)[first(rz)]] = j)
    end
    # a dof that also appears in another column of T is tied by a constraint: leave it in absolute form
    used = zeros(Int, size(T, 1))
    for j in 1:size(T, 2), kk in nzrange(T, j)
        used[rowvals(T)[kk]] += 1
    end
    I_ = collect(1:size(T, 2)); J_ = collect(1:size(T, 2))
    for (w, u) in pairs
        (haskey(col, w) && haskey(col, u) && used[w] == 1 && used[u] == 1) || continue
        push!(I_, col[w]); push!(J_, col[u])
    end
    sparse(I_, J_, ones(length(I_)), size(T, 2), size(T, 2))
end

"""
Default acceptance limit of the final componentwise backward error of the reduced
solve (`solve_constrained`). It equals the algebraic guard used by the verification
and study scripts (`diagnostics["backward_error"] < 1e-9`).
"""
const DEFAULT_MAX_BACKWARD_ERROR = 1e-9

"""
Thrown when the final reduced solution of `solve_constrained` is not accepted:
nonfinite solution values or a nonfinite final componentwise backward error, or a
final backward error above the declared limit. `diagnostics` holds the measured
record (also merged into a caller-supplied diagnostics dictionary before the throw).
"""
struct LinearSolveAcceptanceError <: Exception
    msg::String
    diagnostics::Dict{String,Any}
end
Base.showerror(io::IO, e::LinearSolveAcceptanceError) = print(io, "LinearSolveAcceptanceError: ", e.msg)

function check_max_backward_error(limit)
    limit isa Real && !isnan(limit) && limit > 0 ||
        throw(ArgumentError("max_backward_error must be a positive real (Inf disables only the magnitude bound)"))
    Float64(limit)
end

"Further refinement steps of solve_constrained while the backward error exceeds the acceptance limit (revision R1)."
const EXTRA_REFINE = 8

"Final-solution acceptance: finite values and finite componentwise backward error <= limit."
function accept_solution!(x, err, limit, record)
    finite_x = all(isfinite, x); finite_err = isfinite(err)
    ok = finite_x && finite_err && err <= limit
    merge!(record, Dict{String,Any}("backward_error_limit"=>limit, "solution_finite"=>finite_x, "solution_accepted"=>ok))
    ok && return nothing
    msg = !finite_x ? "nonfinite values in the reduced linear solution" :
          !finite_err ? "nonfinite final componentwise backward error ($err)" :
          "final componentwise backward error $err exceeds the limit $limit (keyword max_backward_error)"
    throw(LinearSolveAcceptanceError(msg * "; algebraic acceptance only, not a physical-accuracy measure", record))
end

"""
Solve subject to x=T*y+g. Refinement uses compensated residuals and accepts only
steps reducing componentwise backward error; `refine` steps are made, and up to `EXTRA_REFINE` (8) more while the
error exceeds `max_backward_error` and still decreases. A small backward error does NOT
bound pressure/flux forward error in an ill-conditioned system. Optional mutable
`diagnostics` receives backward error, accepted steps and correction magnitudes.

Final acceptance: the returned solution must be finite and its final componentwise
backward error max_i |b - A y|_i / (|b| + |A||y|)_i finite and <= `max_backward_error`
(default `DEFAULT_MAX_BACKWARD_ERROR` = 1e-9; `Inf` keeps only the finiteness check).
Otherwise a `LinearSolveAcceptanceError` is thrown after the measured values have been
merged into `diagnostics` (keys `backward_error`, `backward_error_limit`,
`solution_finite`, `solution_accepted`). The check never modifies an accepted solution.

`relative_pairs` (default `nothing`: unchanged) lists (W dof, U dof) pairs, see `relative_pairs(dm)`. Where both
dofs of a pair are free, unconstrained reduced unknowns, the factorisation uses w = W - U instead of W
(y = Q y', matrix Q^T Ar Q, still complex symmetric). The drag then enters on the diagonal of w, not as a
large singular U-W block, which keeps the factorisation stable and sparse at very low conductivity. The residual,
the refinement and the backward error are still evaluated on the original reduced system, and the returned x is
in the original unknowns.

`certify = (; classes, pairs)` (default `nothing`: no extra work) adds an estimated bound of the relative forward
error of the solid displacement, fluid displacement, pore pressure and relative flow to `diagnostics`
(`forward_error`, `forward_error_max`); `classes = dof_classes(dm)`, `pairs = relative_pairs(dm)`. It costs a few
extra solves with the existing factorisation and does not change the solution.
"""
function solve_constrained(A, f, T, g; refine::Int=1, diagnostics=nothing, backend::Symbol=:umfpack, matrix_symmetry::Symbol=:symmetric,
                           max_backward_error::Real=DEFAULT_MAX_BACKWARD_ERROR, relative_pairs=nothing, certify=nothing, cache=nothing)
    refine >= 0 || throw(ArgumentError("refine must be nonnegative"))
    matrix_symmetry in (:symmetric,:general) || throw(ArgumentError("Invalid matrix symmetry declaration"))
    limit = check_max_backward_error(max_backward_error)
    load_solver_backend(backend)
    if cache === nothing
        Tt = sparse(transpose(T)); Ar = Tt*A*T                  # Tt*A*T is already a fresh SparseMatrixCSC
    else                                                         # opt-in reuse (solve_cache.jl)
        cache.T === T || throw(ArgumentError("SolveCache was built for another constraint matrix"))
        Tt = cache.Tt; Ar = reduce_cached!(cache, A)
    end
    b = Tt*(f .- A*g)
    if isempty(b)
        record = Dict{String,Any}("backward_error"=>0.0,"accepted_steps"=>0)
        diagnostics !== nothing && merge!(diagnostics, record)
        x = copy(g)
        accept_solution!(x, 0.0, limit, diagnostics === nothing ? record : diagnostics)
        return x, 0
    end
    Q = relative_pairs === nothing ? nothing : relative_transform(T, relative_pairs)
    Qt = Q === nothing ? nothing : sparse(transpose(Q))
    Af = Q === nothing ? Ar : Qt*Ar*Q
    reuse = cache !== nothing && Q === nothing && backend === :mumps && matrix_symmetry === :symmetric
    F = reuse ? Base.invokelatest(factor_backend_cached,Val(:mumps),cache,Af,diagnostics) :
        Base.invokelatest(factor_backend,Val(backend===:mumps && matrix_symmetry===:general ? :mumps_general : backend),Af,diagnostics)
    try
    fsolve(v) = backend===:umfpack ? F \ v : Base.invokelatest(backend_solve,F,v)
    psolve(v) = Q === nothing ? fsolve(v) : Q*fsolve(Qt*v)
    y = psolve(b)
    residual(y) = accurate_residual(Ar,y,b)
    absAr = abs.(Ar); absb = abs.(b)      # fixed during refinement; built once
    function error_measure(y,r)
        den = absb .+ absAr*abs.(y)
        maximum(abs.(r) ./ max.(den,floatmin(Float64)))
    end
    r = residual(y); err = error_measure(y,r); initial = err
    corrections = Float64[]
    # `refine` steps; while the backward error still exceeds the acceptance limit, up to EXTRA_REFINE further steps
    # (each accepted only if it reduces the error), so that an ill-conditioned frequency is not rejected after one step
    # when refinement can still meet the limit. A solution that meets the limit after `refine` steps is unchanged.
    k = 0
    while k < refine || (err > limit && k < refine + EXTRA_REFINE)
        k += 1
        dy = psolve(r); candidate = y .+ dy
        rc = residual(candidate); ec = error_measure(candidate,rc)
        isfinite(ec) && ec < err || break
        push!(corrections,norm(dy)/max(norm(candidate),floatmin(Float64)))
        y,r,err = candidate,rc,ec
    end
    record = diagnostics === nothing ? Dict{String,Any}() : diagnostics
    merge!(record,Dict("initial_backward_error"=>initial,"backward_error"=>err,
          "accepted_steps"=>length(corrections),"relative_corrections"=>corrections,
          "relative_unknown_pairs"=>Q === nothing ? 0 : nnz(Q)-size(Q,1)))
    if certify !== nothing
        # Forward-error estimate in the factorised unknowns (see forward_error.jl); it does not change y.
        cls = certify.classes === nothing ? zeros(Int, size(Ar,1)) : reduced_classes(T, certify.classes)
        Qp = certify.pairs === nothing ? nothing : relative_transform(T, certify.pairs)
        z = Q === nothing ? y : (2I - Q)*y                       # Q^-1 = 2I - Q (Q = I + E, E^2 = 0)
        rq = Q === nothing ? r : Qt*r; cq = Q === nothing ? b : Qt*b
        adjsolve = matrix_symmetry === :symmetric ? (v -> conj.(fsolve(conj.(v)))) :
                   backend === :umfpack ? (v -> F' \ v) :
                   throw(ArgumentError("The forward-error estimate of a nonsymmetric system needs backend = :umfpack"))
        relraw = hasproperty(certify, :relative_raw) && certify.relative_raw     # W slots already hold W - U
        fe = forward_error_estimate(Af, z, rq, cq, fsolve, adjsolve;
                                    groups=relraw ? forward_error_groups_relative(cls) : forward_error_groups(cls, Q, Qp))
        record["forward_error"] = fe
        record["forward_error_max"] = maximum(values(fe))
    end
    x = T*y .+ g
    accept_solution!(x, err, limit, record)
    x, size(Ar,1)
    finally
        reuse ? Base.invokelatest(release_backend_cached,F) : Base.invokelatest(release_backend,F)
    end
end
