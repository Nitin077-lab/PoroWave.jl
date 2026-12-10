# Freeze the values of a pending reference contract (test/ref/<gate>.json with "values_status": "pending").
#
#   julia --project=. test/freeze_pending_references.jl <host_prefix> <commit> <run_dir> <gate> [<gate> ...]
#
# The pending contract defines the record name, the ordered metric paths and the tolerances; only the values are
# taken from <run_dir>/<record> and the provenance is added. Requirements, checked here: the run is from the declared
# host, ran with POROWAVE_REGRESSION=0 (a pending contract cannot pass a regression run), selected the gate and
# reports it PASS; the gate's test file (`producer`) and the pending contract itself are byte-identical to the files
# hashed in the run's provenance; every value exists, is numeric and finite, and every rtol = 0 entry is an integer.
# A contract that is already frozen is never rewritten. Never run by the test suite. See ref/README.md, section
# "Revision R1 gates (Dec 2026)".
using JSON3, SHA, Dates
include(joinpath(@__DIR__, "regression.jl"))
using .PoroWaveRegression: resolve_path, numeric_flat, REF_DIR

length(ARGS) >= 4 || error("usage: host_prefix commit run_dir gate ...")
host_prefix, commit, rundir = ARGS[1], ARGS[2], ARGS[3]
occursin(r"^[0-9a-f]{7,40}$", commit) || error("commit must be a git hash")
ROOTDIR = normpath(joinpath(REF_DIR, "..", ".."))
prov = JSON3.read(read(joinpath(rundir, "provenance.json"), String))
startswith(String(prov.host), host_prefix) || error("run $rundir is from host $(prov.host), not $host_prefix")
get(prov, :regression_mode, prov.regression_enabled ? "strict" : "0") in ("0", "report") ||
    error("freeze only from a run with POROWAVE_REGRESSION=0 or report (a pending contract cannot pass a strict run)")
summary = JSON3.read(read(joinpath(rundir, "summary.json"), String))
filehash(rel) = bytes2hex(sha256(read(joinpath(ROOTDIR, rel))))
runhash(rel) = String(get(prov.source_sha256, Symbol(rel), ""))

for gate in ARGS[4:end]
    occursin(r"^g[0-9]+$", gate) || error("invalid gate name $gate")
    file = joinpath(REF_DIR, gate * ".json")
    contract_bytes = read(file)
    ref = JSON3.read(String(copy(contract_bytes)))      # String(v) takes over (empties) v: hash the bytes, not a copy
    ref.gate == gate || error("$gate: contract identity mismatch")
    String(get(ref, :values_status, "frozen")) == "pending" || error("$gate: contract is not pending; frozen values are never rewritten")
    gate in String.(prov.selected) || error("$gate: not selected in the run")
    haskey(summary, Symbol(gate)) && String(summary[Symbol(gate)].status) == "PASS" || error("$gate: not PASS in the run")
    producer = String(ref.producer)
    runhash(producer) == filehash(producer) || error("$gate: $producer differs from the file of the run")
    contract_rel = "test/ref/" * gate * ".json"
    runhash(contract_rel) == bytes2hex(sha256(contract_bytes)) || error("$gate: pending contract differs from the one of the run")
    recfile = joinpath(rundir, String(ref.record)); recbytes = read(recfile)
    record = JSON3.read(String(copy(recbytes)))
    entries = Any[]
    for e in ref.entries
        v = resolve_path(record, String(e.path))
        vals, _ = numeric_flat(v)                    # numeric, finite, not Boolean, not ragged, not empty
        e.rtol == 0 && !all(isinteger, vals) && error("$gate $(e.path): exact (rtol 0) entry is not an integer")
        push!(entries, (; path=String(e.path), value=v, rtol=e.rtol, atol=e.atol))
    end
    out = (; schema_version=1, gate, record=String(ref.record), rtol=ref.rtol, values_status="frozen", producer, entries,
           case_identity_contract=Any[],
           source=(; baseline_class="new gate, first reference (revision R1, December 2026)",
                   host=String(prov.host), run_id=String(prov.run_id), run_dir=rundir, commit,
                   record_sha256=bytes2hex(sha256(recbytes)), producer_sha256=filehash(producer),
                   pending_contract_sha256=bytes2hex(sha256(contract_bytes)), julia=String(prov.julia),
                   blas=String(prov.blas), threads=prov.threads, gate_status_in_run="PASS",
                   frozen_utc=string(now(UTC)), tolerance_policy=String(ref.source.tolerance_policy)),
           scope=String(ref.scope))
    tmp = file * ".partial"
    open(io -> JSON3.pretty(io, out), tmp, "w")
    mv(tmp, file; force=true)
    println("froze $gate from $(prov.run_id) ($(length(entries)) entries)")
end
