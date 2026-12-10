# Shared helpers for the verification gates.
using PoroWave, LinearAlgebra, SparseArrays, Printf, Test, JSON3
const P = PoroWave
const ROOT = normpath(joinpath(@__DIR__, ".."))
const RESULTS = get(ENV, "POROWAVE_RESULTS", joinpath(ROOT, "results"))
isdir(RESULTS) || mkpath(RESULTS)

sanitize(x::AbstractFloat) = isfinite(x) ? x : string(x)
sanitize(x::Complex) = [sanitize(real(x)), sanitize(imag(x))]
sanitize(x::AbstractDict) = Dict(string(k) => sanitize(v) for (k, v) in x)
sanitize(x::NamedTuple) = Dict(string(k) => sanitize(v) for (k, v) in pairs(x))
sanitize(x::AbstractVector) = [sanitize(v) for v in x]
sanitize(x::Tuple) = [sanitize(v) for v in x]
sanitize(x) = x

include("atomic_results.jl")

# The frozen UWBASE extraction driver (test/fortran) is compiled once per process into a temporary directory, so no
# platform-specific binary is kept in the repository and a stale binary from another machine is never executed.
const UWBASE_EXE = Ref("")
function uwbase_driver()
    isempty(UWBASE_EXE[]) || return UWBASE_EXE[]
    exe = joinpath(mktempdir(), "uwbase_driver")
    run(Cmd(`gfortran -O0 -ffixed-line-length-none -std=legacy -o $exe driver.f uwbase_extract.f`, dir=joinpath(@__DIR__, "fortran")))
    UWBASE_EXE[] = exe
end

# Python interpreter (with NumPy and SciPy) for the independent reference modules; needed only to regenerate the
# committed reference caches in results/ (copied into each run directory by runtests.jl). Set POROWAVE_PYTHON.
const REFERENCE_PYTHON = get(ENV, "POROWAVE_PYTHON", "python3")

"Write a gate record atomically without duplicating a large sample tree in memory."
save_result(name,d)=write_atomic_result(joinpath(RESULTS,name*".json"),d)

cplx(z) = [real(z), imag(z)]
relmax(a, b) = maximum(abs.(a .- b)) / maximum(abs.(b))
