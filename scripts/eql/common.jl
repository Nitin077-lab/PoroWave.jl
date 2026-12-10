# Shared setup of the earthquake / equivalent-linear verification scripts (protocol: porowave_paper/data/eql/PROTOCOL.md).
using PoroWave, LinearAlgebra, SparseArrays, Printf, JSON3, SHA, Distributed
const P = PoroWave
# Optional frequency-parallel sweeps: EQL_WORKERS > 1 starts that many local worker processes (one MUMPS/UMFPACK
# instance each, single-threaded); each frequency is solved by one worker exactly as by fd_transfer (same code path).
const NWORKERS = parse(Int, get(ENV, "EQL_WORKERS", "1"))
if NWORKERS > 1 && nprocs() == 1
    addprocs(NWORKERS; exeflags=["--startup-file=no", "--heap-size-hint=" * get(ENV, "EQL_WORKER_HEAP", "2500M"),
                                 "--project=" * dirname(Base.active_project())])
end
@everywhere begin
    using PoroWave
    PoroWave.FD_BACKEND[] = Symbol(get(ENV, "EQL_BACKEND", "mumps"))
    # EQL_RELATIVE=1: factorise with the relative unknowns w = W - U (plan Phase 1; gate G72)
    PoroWave.FD_RELATIVE_UNKNOWNS[] = get(ENV, "EQL_RELATIVE", "0") == "1"
    PoroWave.FD_REFINE[] = parse(Int, get(ENV, "EQL_REFINE", "1"))   # refinement steps of fd_solve
    # EQL_BULK=constant_K: strain-compatible skeleton keeps its small-strain drained bulk modulus (review, Nov 2026)
    PoroWave.EQL_CONSTANT_BULK[] = get(ENV, "EQL_BULK", "nu") == "constant_K"
    # EQL_ASSEMBLY=planned: reuse one AssemblyPlan per model (bitwise identical matrices; default original)
    PoroWave.FD_ASSEMBLY[] = Symbol(get(ENV, "EQL_ASSEMBLY", "original"))
    # EQL_REUSE=1: reuse the reduction map and the MUMPS analysis across frequencies (revision R1, Dec 2026; gate G94)
    PoroWave.FD_REUSE[] = get(ENV, "EQL_REUSE", "0") == "1"
    # EQL_PML_RATIO: multiaxial ratio of the PML (default the solver default, 0.02; 0 = classical PML)
    haskey(ENV, "EQL_PML_RATIO") && (PoroWave.FD_PML_RATIO[] = parse(Float64, ENV["EQL_PML_RATIO"]))
    # solver keys of the impermeable and free-draining hydraulic boundary conditions
    const IMPERMEABLE = PoroWave.canonical_surface(:impermeable)
    const FREE_DRAINING = PoroWave.canonical_surface(:free_draining)
    function _eql_worker_row(md, incfun, f, strains, mbe)
        fb = PoroWave.FD_FALLBACKS[]
        w = 2pi * f; inc = incfun(w)
        x = PoroWave.fd_solve(md, w, inc; max_backward_error=mbe)
        (PoroWave.fd_observe(md, x, inc; strains), PoroWave.FD_FALLBACKS[] - fb)
    end
    _eql_peak_rss() = (for l in eachline("/proc/self/status"); startswith(l, "VmHWM") && return parse(Int, split(l)[2]) / 2^20; end; NaN)
end
"fd_transfer with the frequencies distributed over the workers (falls back to fd_transfer without workers)."
function par_transfer(md, freqs, incfun; strains::Bool=false, verbose::Bool=false)
    nprocs() == 1 && return P.fd_transfer(md, freqs, incfun; strains, verbose)
    t0 = time(); mbe = P.FD_MAX_BACKWARD_ERROR[]
    pool = CachingPool(workers())
    res = pmap(f -> _eql_worker_row(md, incfun, f, strains, mbe), pool, freqs)
    clear!(pool)
    P.FD_FALLBACKS[] += sum(last, res)
    verbose && (@printf("    %d frequencies on %d workers, %.1f s\n", length(freqs), nworkers(), time() - t0); flush(stdout))
    permutedims(reduce(hcat, first.(res)))
end
"Peak RSS of the master and of each worker [GiB]."
worker_peaks() = nprocs() == 1 ? Float64[] : [remotecall_fetch(_eql_peak_rss, w) for w in workers()]
const OUT = get(ENV, "EQL_OUT", joinpath(@__DIR__, "..", "..", "results", "eql"))
const RECORD_DIR = get(ENV, "EQL_RECORD", joinpath(@__DIR__, "..", "..", "record"))
isdir(OUT) || mkpath(OUT)

jsonable(x::AbstractFloat) = isfinite(x) ? x : string(x)
jsonable(x::Complex) = [jsonable(real(x)), jsonable(imag(x))]
jsonable(x::AbstractDict) = Dict(string(k) => jsonable(v) for (k, v) in x)
jsonable(x::NamedTuple) = Dict(string(k) => jsonable(v) for (k, v) in pairs(x))
jsonable(x::AbstractVector) = [jsonable(v) for v in x]
jsonable(x::AbstractMatrix) = [jsonable(collect(r)) for r in eachrow(x)]
jsonable(x::Tuple) = [jsonable(v) for v in x]
jsonable(x::Symbol) = string(x)
jsonable(x) = x
function save(name, d)
    d isa AbstractDict && (d["fd_mumps_fallbacks"] = P.FD_FALLBACKS[]; d["pml_ratio"] = P.FD_PML_RATIO[])
    path = joinpath(OUT, name * ".json")
    # revision R1: never replace an existing result silently (concurrent runs with the same configuration);
    # EQL_OVERWRITE=1 allows it; the temporary file is unique to the process
    ow = get(ENV, "EQL_OVERWRITE", "0") == "1"
    isfile(path) && !ow && error("result exists: $path (set EQL_OVERWRITE=1 to replace)")
    tmp = path * ".tmp." * gethostname() * "." * string(getpid()) * "." * string(rand(UInt32))
    open(tmp, "w") do io; JSON3.pretty(io, jsonable(d)); end
    if ow
        mv(tmp, path; force=true)
    else
        # atomic publication without replacement: link(2) fails if the result appeared meanwhile
        try
            hardlink(tmp, path)
        catch err
            rm(tmp; force=true)
            error("result exists or cannot be published: $path ($(err))")
        end
        rm(tmp; force=true)
    end
    println("wrote ", path)
end
function save_csv(name, header, cols)
    path = joinpath(OUT, name * ".csv")
    open(path, "w") do io
        println(io, join(header, ","))
        for i in eachindex(cols[1])
            println(io, join([@sprintf("%.10g", c[i]) for c in cols], ","))
        end
    end
    println("wrote ", path)
end
rss_gib() = parse(Int, split(read("/proc/self/statm", String))[2]) * 4096 / 2^30
peak_rss_gib() = (for l in eachline("/proc/self/status"); startswith(l, "VmHWM") && return parse(Int, split(l)[2]) / 2^20; end; NaN)

const R0 = 2.0; const H0 = 4.0
# CMP_LINER = reference (default: E_l = 100 E_d, t = 0.05 R, the liner of the paper) | concrete (review, Nov 2026:
# E_l = 30 GPa, t = CMP_TL, default 0.3 m, flexibility ratio of order 1-10). Non-default liners tag the output names.
const LINER_KIND = get(ENV, "CMP_LINER", "reference")
LINER_KIND in ("reference", "concrete") || error("CMP_LINER must be reference or concrete")
const TL = LINER_KIND == "concrete" ? parse(Float64, get(ENV, "CMP_TL", "0.3")) : 0.05R0
reference_liner(soil) = LINER_KIND == "concrete" ? Elastic(E=30e9, nu=0.2, rho=2500.0) :
                        Elastic(E=100 * 2soil.G * (1 + soil.nu), nu=0.2, rho=2500.0)
# EQL_SIGMA_FLOOR [kPa] (default 0 = none): lower bound of the geostatic mean effective stress used in the soil curves
const SIGMA_FLOOR = 1e3 * parse(Float64, get(ENV, "EQL_SIGMA_FLOOR", "0"))
"Output-name tag of the review options (empty for the configuration of the paper)."
review_tag() = (LINER_KIND == "concrete" ? "_concrete_t" * replace(string(TL), "." => "p") : "") *
               (SIGMA_FLOOR > 0 ? "_floor" * replace(string(SIGMA_FLOOR / 1e3), r"\.0$" => "") : "") *
               (get(ENV, "EQL_BULK", "nu") == "constant_K" ? "_constK" : "") *
               (get(ENV, "CMP_INTERFACE", "bonded") == "slip" ? "_slip" : "") *
               (startswith(get(ENV, "CMP_INTERFACE", "bonded"), "spring:") ? "_spring_" * replace(ENV["CMP_INTERFACE"][8:end], ":" => "_", "+" => "") : "")

"Sand of the EQL demonstration (protocol B)."
function eql_sand(; kD=1e-4)
    G, nu, n = 60e6, 0.3, 0.38; Ks, Kf = 36e9, 2.2e9
    Kd = 2G * (1 + nu) / (3(1 - 2nu)); a = 1 - Kd / Ks; M = 1 / (n / Kf + (a - n) / Ks)
    Biot(G=G, nu=nu, n=n, rho_s=2650.0, rho_f=1000.0, alpha=a, M=M, kD=kD)
end
with_kD(m::Biot, kD) = Biot(m.G, m.nu, m.n, m.rho_s, m.rho_f, m.alpha, m.invM, kD, m.g, m.tau, m.inertia)

"El Centro 1940 NS (vibrationdata elcentro_NS.dat: time [s], acceleration [g]); returns dt, acc [m/s^2], sha256."
function elcentro()
    path = joinpath(RECORD_DIR, "elcentro_NS.dat")
    rows = [parse.(Float64, split(strip(l))) for l in eachline(path) if !isempty(strip(l))]
    t = [r[1] for r in rows]; a = [r[2] for r in rows] .* 9.80665
    dt = t[2] - t[1]
    maximum(abs.(diff(t) .- dt)) < 1e-9 || error("Non-uniform record sampling")
    (; dt, acc=a, t, sha256=bytes2hex(sha256(read(path))), path)
end

const EQ_TAPER = (hp=(0.05, 0.10), lp=(7.0, 8.0))
eq_taper(f) = P.band_taper(f; EQ_TAPER...)

"Processed record: zero-phase band taper applied in the frequency domain; returns the processed series."
function processed_record(acc, dt; N)
    sp = P.record_spectrum(acc, dt; N)
    Y = [sp.X[k] * eq_taper(sp.f[k]) for k in eachindex(sp.f)]
    P.inverse_real(Y, N)[1:length(acc)]
end

"Max error of a history against a reference, normalized by the reference peak (columns: quantities)."
hist_err(y, r) = maximum(abs.(y .- r)) / maximum(abs.(r))
