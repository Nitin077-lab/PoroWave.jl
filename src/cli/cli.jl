# Command-line driver (bin/porowave.jl calls `cli_main(ARGS)`):
#   porowave.jl run problem.json --out DIR [--phases N] [--quiet] [--no-vtu]
#   porowave.jl validate problem.json
#   porowave.jl help

const CLI_USAGE = """
PoroWave command line

  julia --project=. bin/porowave.jl run problem.json --out DIR [--phases N] [--quiet] [--no-vtu]
      Solve the problem; writes into DIR: summary.json (always), problem.json (the parsed problem) and the
      outputs listed in the problem (defaults: wall.json, liner.json for a lined tunnel; VTU is opt-in).
      --phases N  also writes N phase snapshots field_pNNN.vtu + field.pvd for every vtu output.
      --no-vtu    skips the vtu outputs.
  julia --project=. bin/porowave.jl validate problem.json
      Parse, validate and build the mesh; prints a JSON report (no solve). Exit code 0 = valid, 2 = invalid.
  julia --project=. bin/porowave.jl earthquake problem.json --out DIR [--refine] [--workers N]
      Earthquake analysis of a problem of schema "porowave-earthquake/1" (record, linear or equivalent-linear soil):
      writes summary.json, histories.csv, column.csv, soil_field.csv and soil_field.vtu (ParaView). --refine repeats
      it on the next finer mesh
      and reports the change of the peaks; --workers N solves the frequencies on N parallel processes.
  julia --project=. bin/porowave.jl help
"""

"Write the requested outputs of a solution into `dir`; returns the list of (type, file) written."
function check_output_targets(prob::Problem, dir::AbstractString; phases::Union{Nothing,Int}=nothing, vtu::Bool=true)
    phases === nothing || phases >= 0 || perr("phases must be nonnegative")
    planned = Set(["summary.json", "problem.json"])
    for o in prob.outputs
        (o.file in planned && !(o.type === :summary && o.file == "summary.json")) && perr("output filename collision: ",o.file)
        push!(planned,o.file)
        if o.type === :vtu && vtu
            np = phases === nothing ? get(o.options,"phases",0) : phases
            for name in vcat([first(splitext(o.file))*".pvd"], [@sprintf("%s_p%03d.vtu",first(splitext(o.file)),j) for j in 0:np-1])
                np == 0 && continue
                name in planned && perr("output filename collision: ",name)
                push!(planned,name)
            end
        end
    end
    any(name -> ispath(joinpath(dir,name)) || islink(joinpath(dir,name)),planned) && perr("output files already exist; use a fresh directory")
    planned
end

function write_outputs(sol::Solution, dir::AbstractString; phases::Union{Nothing,Int}=nothing, vtu::Bool=true)
    check_output_targets(sol.problem,dir;phases,vtu)
    mkpath(dir)
    written = Tuple{String,String}[]
    for o in sol.problem.outputs
        f = joinpath(dir, o.file)
        if o.type === :wall
            d = wall_dict(sol; recovered=get(o.options, "recovered", true))
            d === nothing && continue
            write_json(f, d)
        elseif o.type === :liner
            d = liner_dict(sol)
            d === nothing && continue
            write_json(f, d)
        elseif o.type === :points
            write_json(f, points_dict(sol, o.options["points"]; total=get(o.options, "total", true)))
        elseif o.type === :summary
            write_json(f, summary_dict(sol))
        elseif o.type === :vtu
            vtu || continue
            np = phases === nothing ? get(o.options, "phases", 0) : phases
            write_vtu(f, sol; fields=Symbol.(get(o.options, "fields", String[string(x) for x in VTU_FIELDS])), phases=np,
                      total=get(o.options, "total", true))
        end
        push!(written, (string(o.type), f))
    end
    sf = joinpath(dir, "summary.json")
    write_json(sf, summary_dict(sol)); push!(written, ("summary", sf))
    pf = joinpath(dir, "problem.json")
    write_problem(pf, sol.problem); push!(written, ("problem", pf))
    written
end

function cli_parse(args)
    pos = String[]; opts = Dict{String,Any}()
    i = 1
    while i <= length(args)
        a = args[i]
        if a == "--out" || a == "--phases" || a == "--workers"
            i < length(args) || perr("option ", a, " needs a value")
            opts[a[3:end]] = args[i+1]; i += 2
        elseif a == "--quiet" || a == "--no-vtu" || a == "--refine"
            opts[a[3:end]] = true; i += 1
        elseif startswith(a, "--")
            perr("unknown option ", a)
        else
            push!(pos, a); i += 1
        end
    end
    pos, opts
end

"""
    cli_main(args; io=stdout) -> exit code

Entry point of bin/porowave.jl (also callable in-process, e.g. from the tests). Exit codes: 0 ok, 1 usage / runtime
error, 2 invalid problem.
"""
function cli_main(args::AbstractVector{<:AbstractString}; io::IO=stdout, transfer=nothing)
    try
        args in (["--help"], ["-h"]) && (print(io,CLI_USAGE); return 0)
        pos, opts = cli_parse(args)
        isempty(pos) && (print(io, CLI_USAGE); return 1)
        cmd = pos[1]
        if cmd == "help" || cmd == "--help" || cmd == "-h"
            print(io, CLI_USAGE); return 0
        elseif cmd == "validate" && length(pos) == 2 && get(read_json(pos[2]), "schema", "") == EQ_SCHEMA
            p = EarthquakeProblem(pos[2])
            des = eq_design(p; io=devnull); md = des.model
            L = EQ_MESH_LEVELS[p.level]
            rep = Dict{String,Any}("ok" => true, "schema" => EQ_SCHEMA, "analysis" => string(p.analysis), "motion" => string(p.control),
                "record" => Dict("samples" => length(p.acc), "dt" => p.dt, "pga_as_given_g" => maximum(abs, p.acc) / 9.80665, "pga_target_g" => p.pga),
                "soil" => Dict("G" => p.soil.G, "Vs" => sqrt(p.soil.G / density(p.soil)), "kD" => p.soil.kD, "c_h" => diffusivity(p.soil)),
                "model" => Dict("level" => p.level, "elements" => size(md.mesh.E, 2), "unknowns" => size(md.T, 2), "rows" => length(des.rows) - 1,
                                "row_rule_met" => des.rule_met, "elements_per_wavelength_required" => L.nlambda, "box" => Dict(pairs(p.box)),
                                "frequencies" => length(p.freqs), "fmax" => p.fmax))
            JSON3.pretty(io, JSON3.write(json_sanitize(rep))); println(io)
            return 0
        elseif cmd == "earthquake"
            length(pos) == 2 || (print(io, CLI_USAGE); return 1)
            haskey(opts, "out") || perr("earthquake needs --out DIR")
            p = EarthquakeProblem(pos[2])
            tr = transfer === nothing ? fd_transfer : transfer
            println(io, "PoroWave earthquake analysis: ", pos[2], " -> ", opts["out"])
            s0 = run_earthquake(p, opts["out"]; transfer=tr, io)
            if get(opts, "refine", false)
                lv = p.level + 1; lv in keys(EQ_MESH_LEVELS) || perr("--refine: the problem already uses the finest mesh level")
                println(io, "refined mesh (level ", lv, "):")
                s1 = run_earthquake(p, joinpath(opts["out"], "refined"); level=lv, transfer=tr, io)
                ch = Dict(q => abs(s1["liner_peaks"][q]["peak"] - s0["liner_peaks"][q]["peak"]) / s1["liner_peaks"][q]["peak"] for q in ("N", "M", "p"))
                @printf(io, "change of the peaks on the refined mesh: N %.2f %%, M %.2f %%, p %.2f %%\n", 100ch["N"], 100ch["M"], 100ch["p"])
                open(f -> JSON3.pretty(f, Dict("level" => p.level, "refined_level" => lv, "relative_change" => ch)), joinpath(opts["out"], "refinement.json"), "w")
            end
            return 0
        elseif cmd == "validate"
            length(pos) == 2 || (print(io, CLI_USAGE); return 1)
            prob = Problem(pos[2])
            rep = validate_problem(prob)
            JSON3.pretty(io, JSON3.write(json_sanitize(rep))); println(io)
            return 0
        elseif cmd == "run"
            length(pos) == 2 || (print(io, CLI_USAGE); return 1)
            haskey(opts, "out") || perr("run needs --out DIR")
            quiet = get(opts, "quiet", false)
            phases = haskey(opts, "phases") ? parse(Int, opts["phases"]) : nothing
            prob = Problem(pos[2])
            quiet || println(io, "PoroWave run: ", pos[2], " -> ", opts["out"])
            check_output_targets(prob, opts["out"]; phases, vtu=!get(opts,"no-vtu",false))
            sol = solve(prob; verbose=!quiet)
            written = write_outputs(sol, opts["out"]; phases=phases, vtu=!get(opts, "no-vtu", false))
            if !quiet
                t = sol.timings
                @printf(io, "  omega = %.6g rad/s (f = %.4g Hz), k = %.6g 1/m, lambda = %.4g m\n", sol.omega, sol.omega / 2pi, real(sol.inc.k), 2pi / real(sol.inc.k))
                @printf(io, "  dofs %d (reduced %d); incident %.2fs setup %.2fs assemble %.2fs solve %.2fs total %.2fs\n",
                        sol.dm.n, sol.raw.ndof, t.incident, t.setup, t.assemble, t.solve, t.total)
                for (ty, f) in written
                    println(io, "  wrote ", ty, ": ", f)
                end
            end
            return 0
        else
            print(io, CLI_USAGE); return 1
        end
    catch e
        if e isa ProblemError
            println(io, "invalid problem: ", e.msg); return 2
        elseif e isa ArgumentError
            println(io, "invalid model: ", e.msg); return 2
        end
        rethrow()
    end
end
