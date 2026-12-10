# Run all verification gates: julia --project=. runtests.jl [g1 g2 ...]
# Each gate writes results/<gate>.json; a summary is written to results/summary.json.
using Printf, Dates, SHA, Sockets, JSON3, LinearAlgebra
include(joinpath(@__DIR__,"test","regression.jl"))
# Comparison of every gate record with the stored results in test/ref (POROWAVE_REGRESSION):
#   report (default)  compare and report; PASS/FAIL comes from the acceptance tests of each gate. The stored values agree
#                     to 1e-8 only on the computer on which they were stored; elsewhere round-off differences are expected.
#   strict (or 1)     a gate also fails when its record differs from the stored results beyond 1e-8 (reference computer).
#   0                 no comparison.
const REGRESSION_MODE = let v = get(ENV,"POROWAVE_REGRESSION","report")
    v in ("1","strict") ? "strict" : v in ("report","0") ? v : error("POROWAVE_REGRESSION must be report, strict (1) or 0")
end
const REGRESSION_ENABLED = REGRESSION_MODE == "strict"

const GATES = [("g1", "g1_element.jl"), ("g2", "g2_mms.jl"), ("g3", "g3_rayleigh.jl"), ("g4", "g4_pml.jl"),
               ("g5", "g5_drained.jl"), ("g6", "g6_undrained.jl"), ("g7", "g7_deep.jl"), ("g8", "g8_radial.jl"),
               ("g9", "g9_lined.jl"), ("g10", "g10_slip.jl"), ("g11", "g11_drained.jl"), ("g12", "g12_equal_order.jl"),
               ("g13", "g13_timedomain.jl"), ("g14", "g14_absorbing.jl"), ("g15", "g15_robustness.jl"),
               ("g16", "g16_highfreq.jl"), ("g17", "g17_mms_tunnel.jl"), ("g18", "g18_constraints.jl"),
               ("g19", "g19_conservation.jl"), ("g20", "g20_transmission.jl"), ("g21", "g21_mixed_transient.jl"),
               ("g22", "g22_local_fluid.jl"), ("g23", "g23_conservative.jl"), ("g24", "g24_conservative_rt1.jl"), ("g25", "g25_conservative_boundary.jl"), ("g26", "g26_conservative_external.jl"), ("g27", "g27_conservative_layers.jl"), ("g28", "g28_conservative_matrices.jl"), ("g29", "g29_conservative_transient.jl"), ("g30", "g30_conservative_energy.jl"), ("g31", "g31_conservative_stiff.jl"), ("g32", "g32_production_relaxation.jl"), ("g33", "g33_conservative_waves.jl"), ("g34", "g34_viscous_continuum_wave.jl"), ("g35", "g35_wave_boundary_controls.jl"), ("g36", "g36_conservative_rayleigh.jl"), ("g37", "g37_wall_hydraulic_diagnosis.jl"), ("g38", "g38_radial_hydraulic_topology.jl"), ("g39", "verify_continuous_relative_transform.jl")]
append!(GATES,[("g40","g40_curved_piola.jl"),("g41","g41_curved_lined_hydraulics.jl"),("g42","g42_annulus_reference_holdout.jl"),("g43","g43_curved_mechanical_audit.jl")])
push!(GATES,("g44","g44_interface_refinement.jl"))
push!(GATES,("g45","g45_interface_resolution.jl"))
push!(GATES,("g46","g46_radial_interface_power.jl"))
push!(GATES,("g47","g47_interface_quadrature.jl"))
push!(GATES,("g48","g48_radial_gradient_design.jl"))
push!(GATES,("g49","g49_local_gradient_resolution.jl"))
push!(GATES,("g50","g50_radial_order_compatibility.jl"))
push!(GATES,("g51","g51_residual_driven_resolution.jl"))
push!(GATES,("g71","g71_eql_units.jl"))
push!(GATES,("g72","g72_relative_unknowns.jl"))
push!(GATES,("g74","g74_dynamic_drag.jl"))
push!(GATES,("g75","g75_model_checks.jl"))
push!(GATES,("g76","g76_forward_error.jl"))
push!(GATES,("g77","g77_relative_assembly.jl"))
push!(GATES,("g78","g78_layered_free_field.jl"))
push!(GATES,("g79","g79_layered_fe.jl"))
push!(GATES,("g93","g93_eq_interface_spring.jl"))
push!(GATES,("g94","g94_solve_cache.jl"))
push!(GATES,("g95","g95_eql_region_gmax.jl"))
push!(GATES,("g96","g96_length_average.jl"))
push!(GATES,("g97","g97_strain_map_jacobian.jl"))
push!(GATES,("g98","g98_refinement_acceptance.jl"))
push!(GATES,("g100","g100_multiaxial_pml.jl"))
const TEST_TIERS = Dict("fast"=>["g1","g2","g3","g18","g71"],
    "merge"=>["g1","g2","g3","g5","g6","g8","g9","g10","g11","g18","g20"],
    "nightly"=>first.(GATES),
    # Self-contained gates: they need only this source tree (no reference files, no external solution file, no Python
    # tools, no frozen numbers). Measured on a source-only copy, 13 Nov 2026 (about 6 minutes on 4 threads).
    "portable"=>vcat(Sys.which("gfortran") === nothing ? String[] : ["g1"],
        ["g2","g4","g11","g16","g17","g18","g19","g20","g21","g22","g23","g24","g25","g27","g28","g29","g30","g31","g32",
         "g33","g34","g35","g36","g39","g40","g71","g74","g75","g76","g77","g78","g79"]))
tier = get(ENV,"POROWAVE_TEST_TIER","nightly")
haskey(TEST_TIERS,tier) || error("Unknown POROWAVE_TEST_TIER=$tier; choose portable, fast, merge or nightly")
sel = isempty(ARGS) ? TEST_TIERS[tier] : lowercase.(ARGS)
unknown = setdiff(sel, first.(GATES))
isempty(unknown) || error("unknown gates: $unknown")
# Gates with optional external requirements are left out of a tier run (with a note) when the requirement is missing;
# named explicitly on the command line they always run.
const MUMPS_GATES = ["g94"]                                            # MUMPS.jl
const MPMATH_GATES = ["g37","g38","g41","g42","g43","g44","g45","g46","g47","g48","g49","g50","g51"]  # Python + mpmath
const FORTRAN_GATES = ["g1","g12"]                                      # gfortran (element of the earlier code)
const SKIPPED = Dict{String,String}()       # gate => reason; written to summary.json and provenance.json
function skip_missing!(gates, available, what)
    global sel
    (isempty(ARGS) && !available && any(in(sel), gates)) || return
    println("NOTE: ", join(filter(in(sel), gates), ", "), " skipped (needs ", what, ")")
    for g in filter(in(sel), gates); SKIPPED[g] = "needs " * what; end
    sel = filter(g -> !(g in gates), sel)
end
skip_missing!(MUMPS_GATES, Base.find_package("MUMPS") !== nothing,
              "the optional MUMPS.jl: julia --project=. -e 'using Pkg; Pkg.add(\"MUMPS\")'")
# one Python for every reference program: POROWAVE_PYTHON (default python3) also sets ANNULUS_REF_PYTHON
haskey(ENV, "POROWAVE_PYTHON") && get!(ENV, "ANNULUS_REF_PYTHON", ENV["POROWAVE_PYTHON"])
const PYTHON_OK = let py = get(ENV, "ANNULUS_REF_PYTHON", get(ENV, "POROWAVE_PYTHON", "python3")), err = IOBuffer()
    ok = try
        success(pipeline(`$py -c "import numpy, scipy, mpmath"`; stdout=devnull, stderr=err))
    catch e
        print(err, sprint(showerror, e)); false
    end
    if !ok
        lines = split(String(take!(err)), '\n'; keepempty=false)
        println("NOTE: Python check failed for ", py, isempty(lines) ? "" : ": " * strip(lines[end]))
    end
    ok
end
skip_missing!(MPMATH_GATES, PYTHON_OK,
              "Python 3 with numpy, scipy and mpmath: pip install numpy scipy mpmath; set POROWAVE_PYTHON if not python3")
skip_missing!(FORTRAN_GATES, Sys.which("gfortran") !== nothing, "gfortran")
isempty(ARGS) && tier == "portable" && Sys.which("gfortran") === nothing && (println("NOTE: g1 skipped (needs gfortran)"); SKIPPED["g1"] = "needs gfortran")
if "g51" in sel && isempty(ARGS) && isempty(get(ENV,"POROWAVE_G49_SEED",""))
    # G51 starts from the state of a G49 run; without POROWAVE_G49_SEED it is left out of a tier run (named explicitly,
    # it still requires the seed)
    println("NOTE: g51 skipped (it needs POROWAVE_G49_SEED, the stored G49 state of the reference computer; see test/ref/README.md)")
    SKIPPED["g51"] = "needs POROWAVE_G49_SEED"
    sel = filter(!=("g51"), sel)
end
if "g51" in sel
    seed=get(ENV,"POROWAVE_G49_SEED","")
    isempty(seed) && error("G51 requires explicit POROWAVE_G49_SEED; no implicit reuse or skipped pass")
    strip(read(joinpath(seed,"exit_status"),String))=="0" || error("G51 seed run did not finish successfully")
    contract=JSON3.read(read(joinpath(@__DIR__,"test","ref","g51_seed_contract.json"),String))
    for (name,expected) in ((contract.record,contract.record_sha256),(contract.state,contract.state_sha256))
        bytes2hex(sha256(read(joinpath(seed,"results",name))))==expected || error("G51 frozen seed SHA mismatch")
    end
end
# Each invocation owns a new results directory. Partial reruns cannot replace a full-suite claim.
runid = Dates.format(now(UTC), "yyyymmddTHHMMSSsss") * "_" * string(getpid())
runroot = joinpath(@__DIR__,"results","runs",runid)
mkpath(runroot)
ENV["POROWAVE_RESULTS"] = runroot
# Immutable copies of independently generated reference caches used by legacy gates.
for name in (isdir(joinpath(@__DIR__,"results")) ? readdir(joinpath(@__DIR__,"results")) : String[])   # a source-only tree has none
    occursin("ref",name) && endswith(name,".json") || continue
    cp(joinpath(@__DIR__,"results",name),joinpath(runroot,name))
end
hashes = Dict{String,String}()
for folder in ("src","test","scripts")
    isdir(joinpath(@__DIR__,folder)) || continue
    for (root,_,files) in walkdir(joinpath(@__DIR__,folder)), name in files
        any(ext -> endswith(name,ext), (".jl",".f",".py",".json")) || continue
        path=joinpath(root,name); hashes[relpath(path,@__DIR__)]=bytes2hex(sha256(read(path)))
    end
end
for name in ("Project.toml","Manifest.toml","runtests.jl")
    path=joinpath(@__DIR__,name); isfile(path) && (hashes[name]=bytes2hex(sha256(read(path))))
end
refs=Dict(name=>bytes2hex(sha256(read(joinpath(runroot,name)))) for name in readdir(runroot))
tust_path=get(ENV,"TUST_PATH",normpath(joinpath(@__DIR__,"..","..","revised_solution","julia","TUSTRevised.jl")))
if isfile(tust_path)
    refs["TUST_PATH:"*abspath(tust_path)]=bytes2hex(sha256(read(tust_path)))
    # Current TUSTRevised is standalone. Hash adjacent Julia sources as well so
    # any future local include dependency remains in the provenance inventory.
    for (folder,_,files) in walkdir(dirname(tust_path)),name in files
        endswith(name,".jl") || continue
        path=joinpath(folder,name);refs["analytical_source:"*abspath(path)]=bytes2hex(sha256(read(path)))
    end
end
open(joinpath(runroot,"provenance.json"),"w") do io
    JSON3.pretty(io,Dict("run_id"=>runid,"julia"=>string(VERSION),"host"=>gethostname(),
        "threads"=>Threads.nthreads(),"blas"=>string(BLAS.get_config()),"selected"=>sel,
        "regression_enabled"=>REGRESSION_ENABLED,"regression_mode"=>REGRESSION_MODE,"skipped"=>SKIPPED,"test_tier"=>isempty(ARGS) ? tier : "explicit",
        "source_sha256"=>hashes,"reference_sha256"=>refs))
end
println("RUN_DIRECTORY=",runroot)
status = Dict{String,Any}()
for (g, f) in GATES
    g in sel || continue
    t0 = time()
    ok = try
        # each gate runs in a fresh module so that its constants do not collide
        m = Module(Symbol("Gate_", g))
        Core.eval(m, :(include(x) = Base.include($m, x)))
        Base.include(m, joinpath(@__DIR__, "test", f))
        REGRESSION_ENABLED && PoroWaveRegression.check_gate(g;
            runroot,gate_passed=true,started_unix=t0)
        true
    catch e
        @warn "gate $g failed" exception = (e, catch_backtrace())
        false
    end
    # package-global solver settings back to their defaults (a gate that changes them must not affect the next one)
    let pw = get(Base.loaded_modules, Base.PkgId(Base.UUID("7ae37fde-06cf-4527-b952-c2a5e1c06082"), "PoroWave"), nothing)
        if pw !== nothing
            pw.FD_BACKEND[] = :umfpack; pw.FD_REUSE[] = false; pw.FD_CACHE[] = nothing
            pw.FD_PML_RATIO[] = 0.02; pw.FD_RELATIVE_UNKNOWNS[] = false
        end
    end
    stored = REGRESSION_MODE == "strict" ? (ok ? "identical within 1e-8" : "failed or differs; see the warning above") : ""
    if ok && REGRESSION_MODE == "report"
        # only a numerical difference of a complete, correctly bound record is an expected difference; anything else
        # (missing or stale record, broken SHA binding, changed case identity, unreadable JSON) fails the gate
        stored = try
            PoroWaveRegression.check_gate(g; runroot, gate_passed=true, started_unix=t0, io=devnull)
            "identical within 1e-8"
        catch e
            msg = sprint(showerror, e)
            if occursin("pending", msg)
                "no stored values yet"
            elseif occursin("numerical regression failed", msg)
                "differs beyond 1e-8 (numerical difference, missing quantity, changed shape or non-finite value; see $(g)_regression.json)"
            else
                @warn "gate $g: comparison with the stored results failed" exception = e
                ok = false
                "comparison failed: " * first(msg, 200)
            end
        end
    end
    status[g] = (ok ? "PASS" : "FAIL", round(time() - t0; digits=1), stored)
    @printf("==> %s %s (%.1f s)%s\n", g, ok ? "PASS" : "FAIL", time() - t0, isempty(stored) ? "" : "  stored results: " * stored)
    flush(stdout); flush(stderr)
end
for (g, why) in sort(collect(SKIPPED))
    status[g] = ("SKIPPED", 0.0, why)
end
open(joinpath(runroot, "summary.json"), "w") do io
    println(io, "{")
    ks = sort(collect(keys(status)))
    for (i, k) in enumerate(ks)
        @printf(io, "  \"%s\": {\"status\": \"%s\", \"seconds\": %.1f, \"stored_results\": \"%s\"}%s\n", k, status[k][1], status[k][2], status[k][3], i < length(ks) ? "," : "")
    end
    println(io, "}")
end
any(v[1] == "FAIL" for v in values(status)) && exit(1)

isempty(SKIPPED) || println("SKIPPED: ", join(sort(collect(keys(SKIPPED))), ", "), " (see summary.json)")
