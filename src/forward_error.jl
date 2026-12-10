# Forward-error estimate of the reduced linear solve (work package 12 of planning/ROBUST_SOLVER_PLAN_20261113.md).
#
# `solve_constrained` accepts a solution on its componentwise backward error. That number says the computed solution
# solves a nearby system; it does not say the solution is close to the exact one. In saturated ground of low
# conductivity the drag terms are many orders larger than the stiffness, the system is ill-conditioned, and the
# small quantities (the relative flow W - U, the pore pressure) can be wrong with a backward error of 1e-16.
#
# For the system that is factorised, K z = c (K = Af, z in the factorised unknowns), the standard componentwise
# bound (Higham, Accuracy and Stability of Numerical Algorithms, 2nd ed., eq. 7.31; LAPACK xGERFS) is
#     |z - z_exact| <= |K^-1| ( |r| + gamma (|K| |z| + |c|) ),   gamma = (nz + 1) eps,
# with r the residual and nz the largest number of entries in a row. For a group of unknowns selected (or combined)
# by a real matrix S the bound of max |S (z - z_exact)| is || S K^-1 diag(w) ||_inf, estimated with Higham's 1-norm
# estimator from a few solves with K and K^H. Groups: solid displacement U, fluid displacement W, pore pressure p,
# and the relative flow W - U. The relative flow carries one more term: the solution is stored as U and W, so
# W - U cannot be more accurate than eps max|U|.

"1-norm estimate of a linear map B: C^k -> C^n given x -> B x and v -> B^H v (Higham 1988, complex form)."
function norm1_estimate(apply, applyH, k::Int; maxiter::Int=5)
    k == 0 && return 0.0
    sgn(v) = [iszero(t) ? one(ComplexF64) : t / abs(t) for t in v]
    x = fill(ComplexF64(1 / k), k)
    y = apply(x); est = sum(abs, y)
    k == 1 && return est
    z = applyH(sgn(y)); jold = 0
    for _ in 2:maxiter
        j = argmax(abs.(z))
        j == jold && break
        x = zeros(ComplexF64, k); x[j] = 1
        y = apply(x); new = sum(abs, y)
        new <= est && break
        est = new; jold = j
        z = applyH(sgn(y))
    end
    alt = ComplexF64[(-1)^(i + 1) * (1 + (i - 1) / (k - 1)) for i in 1:k]
    max(est, 2 * sum(abs, apply(alt)) / (3k))
end

"Class of every reduced unknown (1 solid displacement, 2 fluid displacement, 3 pore pressure, 0 other) from the raw classes."
function reduced_classes(T::SparseMatrixCSC, raw::AbstractVector{<:Integer})
    cls = zeros(Int, size(T, 2))
    for j in 1:size(T, 2)
        rz = nzrange(T, j); isempty(rz) && continue
        kbest = argmax(abs.(view(nonzeros(T), rz)))
        cls[j] = raw[rowvals(T)[rz[kbest]]]
    end
    cls
end

"Raw dof classes of a DofMap: 1 = U, 2 = W, 3 = p."
function dof_classes(dm::DofMap)
    raw = zeros(Int, dm.n)
    for k in axes(dm.U, 2), i in 1:2
        dm.U[i, k] > 0 && (raw[dm.U[i, k]] = 1)
        dm.W[i, k] > 0 && (raw[dm.W[i, k]] = 2)
    end
    for k in eachindex(dm.P)
        dm.P[k] > 0 && (raw[dm.P[k]] = 3)
    end
    raw
end

"""
    forward_error_estimate(K, z, r, c, solve, adjsolve; groups) -> Dict(name => bound)

Estimated bound of max |S (z - z_exact)| / max |S z| for every group `name => S` (real sparse matrix acting on z),
for the computed solution z of K z = c with residual r. `solve(v)` = K^-1 v, `adjsolve(v)` = K^-H v.
"""
function forward_error_estimate(K::SparseMatrixCSC, z, r, c, solve, adjsolve; groups)
    n = size(K, 1)
    nzrow = zeros(Int, n)
    for i in rowvals(K); nzrow[i] += 1; end
    gamma = (maximum(nzrow; init=0) + 1) * eps(Float64)
    w = abs.(r) .+ gamma .* (abs.(K) * abs.(z) .+ abs.(c))
    out = Dict{String,Float64}()
    for (name, S) in groups
        k = size(S, 1)
        den = k == 0 ? 0.0 : maximum(abs, S * z)
        if k == 0 || den == 0
            out[name] = k == 0 ? 0.0 : Inf
            continue
        end
        St = sparse(transpose(S))
        # || S K^-1 diag(w) ||_inf = || diag(w) K^-H S^T ||_1
        num = norm1_estimate(x -> w .* adjsolve(St * x), v -> S * solve(w .* v), k)
        out[name] = num / den
    end
    out
end

"Selection matrix of the listed reduced unknowns (rows) out of n."
selector(idx::AbstractVector{Int}, n::Int) = sparse(collect(1:length(idx)), idx, ones(length(idx)), length(idx), n)

"""
Groups of the forward-error estimate in the factorised unknowns. `cls` = class of every reduced unknown, `Q` = the
relative transform of the factorisation (or nothing), `Qp` = the relative transform of all eligible (W, U) pairs.
"""
function forward_error_groups(cls::Vector{Int}, Q, Qp)
    n = length(cls)
    groups = Pair{String,SparseMatrixCSC{Float64,Int}}[]
    iu = findall(==(1), cls); iw = findall(==(2), cls); ip = findall(==(3), cls)
    isempty(iu) || push!(groups, "U" => selector(iu, n))
    isempty(ip) || push!(groups, "p" => selector(ip, n))
    if !isempty(iw)
        Sw = selector(iw, n)
        push!(groups, "W" => (Q === nothing ? Sw : Sw * Q))                 # W = w + U in the factorised unknowns
        if Qp !== nothing
            rowcount = zeros(Int, n)
            for i in rowvals(Qp); rowcount[i] += 1; end
            paired = [j for j in iw if rowcount[j] > 1]
            if !isempty(paired)
                Sf = selector(paired, n)
                # relative flow: (2I - Qp) picks W - U from absolute unknowns; in relative unknowns it is the unknown itself
                push!(groups, "W-U" => (Q === nothing ? Sf * (2I - Qp) : Sf * (2I - Qp) * Q))
            end
        end
    end
    isempty(groups) && push!(groups, "all" => sparse(1.0I, n, n))
    groups
end

"Groups when the system is assembled in relative-flow unknowns: U, p and the relative flow itself."
function forward_error_groups_relative(cls::Vector{Int})
    n = length(cls)
    groups = Pair{String,SparseMatrixCSC{Float64,Int}}[]
    for (name, c) in (("U", 1), ("p", 3), ("W-U", 2))
        idx = findall(==(c), cls)
        isempty(idx) || push!(groups, name => selector(idx, n))
    end
    isempty(groups) && push!(groups, "all" => sparse(1.0I, n, n))
    groups
end
