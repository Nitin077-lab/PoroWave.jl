# Reuse across repeated constrained solves with one constraint matrix T and a fixed sparsity pattern of A (frequency
# sweeps of one model): the reduction T' A T as a fixed sparse map of the values of A, and, with MUMPS, the symbolic
# analysis of the reduced matrix. Opt-in (revision R1, Dec 2026): `cache` of solve_constrained, FD_REUSE for fd_solve.
# The default path is unchanged. The reused path gives the same system up to the summation order of T' A T and the
# pivot sequence of the first analysis; every solve passes the same backward-error acceptance as the default path.

"""
    SolveCache(T)

Cache of repeated `solve_constrained` calls with constraint matrix `T`: reduction map R (nonzeros of T' A T =
R x nonzeros of A, built on the first call and rebuilt when the pattern of A changes), the reduced pattern, and the
backend instance holding the symbolic analysis (MUMPS). `builds` counts map builds, `hits` reuses of the map.
"""
mutable struct SolveCache
    T::SparseMatrixCSC{Float64,Int}
    Tt::SparseMatrixCSC{Float64,Int}
    colptr::Vector{Int}
    rowval::Vector{Int}
    R::SparseMatrixCSC{Float64,Int}
    rcolptr::Vector{Int}
    rrowval::Vector{Int}
    m::Int
    handle::Any
    handle_build::Int
    builds::Int
    hits::Int
    factor_reuses::Int
end
SolveCache(T::SparseMatrixCSC) = SolveCache(T, sparse(transpose(T)), Int[], Int[], spzeros(0, 0), Int[], Int[], size(T, 2),
                                            nothing, 0, 0, 0, 0)

"Build the reduction map of `c` for the pattern of `A`."
function build_reduction!(c::SolveCache, A::SparseMatrixCSC)
    Tt = c.Tt; tr = rowvals(Tt); tv = nonzeros(Tt); ar = rowvals(A)
    I = Int[]; J = Int[]; K = Int[]; W = Float64[]
    sizehint!(I, nnz(A)); sizehint!(J, nnz(A)); sizehint!(K, nnz(A)); sizehint!(W, nnz(A))
    for j in 1:size(A, 2), k in nzrange(A, j)
        i = ar[k]
        for ip in nzrange(Tt, i), iq in nzrange(Tt, j)
            push!(I, tr[ip]); push!(J, tr[iq]); push!(K, k); push!(W, tv[ip] * tv[iq])
        end
    end
    P = sparse(I, J, ones(length(I)), c.m, c.m)
    pr = rowvals(P)
    pos = Vector{Int}(undef, length(I))
    for t in eachindex(I)
        r = nzrange(P, J[t]); pos[t] = r[searchsortedfirst(view(pr, r), I[t])]
    end
    c.R = sparse(pos, K, W, nnz(P), nnz(A))
    c.rcolptr = copy(P.colptr); c.rrowval = copy(pr)
    c.colptr = copy(A.colptr); c.rowval = copy(ar)
    c.builds += 1
    c
end

"Reduced matrix T' A T through the cached map (rebuilt if the pattern of A differs from the cached one)."
function reduce_cached!(c::SolveCache, A::SparseMatrixCSC)
    size(A, 1) == size(c.T, 1) || throw(ArgumentError("Matrix and constraint sizes differ"))
    if A.colptr == c.colptr && rowvals(A) == c.rowval
        c.hits += 1
    else
        build_reduction!(c, A)
    end
    SparseMatrixCSC(c.m, c.m, c.rcolptr, c.rrowval, c.R * nonzeros(A))
end

"Release the backend instance held by the cache."
function release_cache!(c::SolveCache)
    c.handle === nothing || Base.invokelatest(release_cached_handle, c.handle)
    c.handle = nothing
    nothing
end

"Factor with reuse of the analysis held by `cache` (backend extensions); default: an ordinary factorization."
factor_backend_cached(v::Val, cache, A, diagnostics) = factor_backend(v, A, diagnostics)
"Release a factor returned by factor_backend_cached (the cached instance itself stays alive)."
release_backend_cached(F) = release_backend(F)
release_cached_handle(h) = nothing
