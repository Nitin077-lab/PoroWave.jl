#!/usr/bin/env julia
# PoroWave command line. Run from the package root:
#   julia --project=. bin/porowave.jl run problem.json --out DIR
#   julia --project=. bin/porowave.jl validate problem.json
#   julia --project=. bin/porowave.jl earthquake problem.json --out DIR [--refine] [--workers N]
#   julia --project=. bin/porowave.jl help
using PoroWave
# --workers N: the frequencies of an earthquake analysis are solved on N worker processes (each solves whole
# frequencies with the same code as the serial run; results are identical up to round-off of the linear solver).
let k = findfirst(==("--workers"), ARGS)
    if k !== nothing && k < length(ARGS)
        n = parse(Int, ARGS[k+1])
        if n > 1
            @eval using Distributed
            @eval addprocs($n; exeflags=["--startup-file=no", "--project=" * dirname(Base.active_project())])
            @eval @everywhere using PoroWave
            @eval @everywhere function _pw_row(md, incfun, f, strains)
                w = 2pi * f; inc = incfun(w)
                PoroWave.fd_observe(md, PoroWave.fd_solve(md, w, inc), inc; strains)
            end
            @eval function _pw_transfer(md, freqs, incfun; strains::Bool=false, verbose::Bool=false)
                t0 = time()
                rows = pmap(f -> _pw_row(md, incfun, f, strains), CachingPool(workers()), freqs)
                verbose && println("    ", length(freqs), " frequencies on ", nworkers(), " workers, ", round(time() - t0; digits=1), " s")
                permutedims(reduce(hcat, rows))
            end
            exit(Base.invokelatest(PoroWave.cli_main, ARGS; transfer=Base.invokelatest(getfield, Main, :_pw_transfer)))
        end
    end
end
exit(PoroWave.cli_main(ARGS))
