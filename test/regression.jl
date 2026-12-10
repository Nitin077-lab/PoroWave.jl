module PoroWaveRegression
using JSON3, SHA, Printf, LinearAlgebra
const REF_DIR = joinpath(@__DIR__, "ref")

function resolve_path(doc, path::AbstractString)
    x = doc
    for segment in split(path, '/'; keepempty=false)
        m = match(r"^([^\[\]]*)((?:\[\d+\])*)$", segment)
        isnothing(m) && error("Invalid reference path: $path")
        isempty(m.captures[1]) || (x = x[m.captures[1]])
        for idx in eachmatch(r"\[(\d+)\]", m.captures[2])
            x = x[parse(Int, idx.captures[1])]
        end
    end
    x
end

function numeric_flat(x)
    x isa Bool && error("Boolean is not a numerical regression quantity")
    if x isa Real
        isfinite(x) || error("Nonfinite regression value")
        y=Float64(x); isfinite(y) || error("Regression value overflows Float64")
        return [y], ()
    end
    x isa AbstractVector || error("Regression value is not numeric")
    isempty(x) && error("Empty regression quantity")
    children = numeric_flat.(x)
    all(last(c) == last(first(children)) for c in children) || error("Ragged regression array")
    vcat(first.(children)...), (length(x), last(first(children))...)
end

"Fixed-reference norms; no fitting and no normalization from fresh values."
function compare_values(reference, fresh; rtol=1e-8, atol=0.)
    r, rs = numeric_flat(reference); f, fs = numeric_flat(fresh)
    rs == fs || error("Regression shape changed: $rs to $fs")
    isfinite(rtol) && isfinite(atol) && rtol >= 0 && atol >= 0 || error("Invalid tolerance")
    d = f-r
    peak = maximum(abs, r); delta = maximum(abs, d)
    l2 = norm(r); dl2 = norm(d)
    (;pass=delta <= atol+rtol*peak && dl2 <= sqrt(length(r))*atol+rtol*l2,
      absolute_max=delta, fixed_reference_peak=peak,
      relative_max=peak==0 ? (delta==0 ? 0. : nothing) : delta/peak,
      absolute_L2=dl2, fixed_reference_L2=l2,
      relative_L2=l2==0 ? (dl2==0 ? 0. : nothing) : dl2/l2,
      rtol,atol,shape=rs)
end

"Resolve the single source-proved G44 label migration; no generic missing-key fallback."
function reference_entry(ref, record, path; record_producer_sha256=nothing)
    rule=get(ref,:schema_alias,nothing)
    isnothing(rule) && return (;value=resolve_path(record,path),resolved_path=path)
    rule.version=="g44_radial_traction_phase_v1" || error("Unknown schema alias")
    get(ref,:gate,"")=="g44" && ref.record=="g44_interface_refinement.json" || error("Wrong schema-alias gate")
    ref.source.record_sha256=="0dba31f0b9f68843abe2003a5bdcf6454ffd98fcc9693ab5ace44ffc11dd8a74" || error("Wrong historical G44 record")
    proofpath=joinpath(REF_DIR,"g44_schema_alias_v1.json")
    proofbytes=read(proofpath)
    bytes2hex(sha256(proofbytes))==rule.proof_sha256 || error("Schema proof SHA mismatch")
    proof=JSON3.read(String(proofbytes))
    proof.schema_alias_version==rule.version && proof.gate==ref.gate || error("Schema proof identity mismatch")
    record_producer_sha256 in (proof.historical_producer_sha256,proof.current_producer_sha256) || error("Unqualified schema producer")
    m=match(r"^cases\[(1|4|6|8)\]/trace/maximum_normal_traction_phase_error_rad\[1\]$",path)
    isnothing(m) && return (;value=resolve_path(record,path),resolved_path=path)
    i=parse(Int,m.captures[1]); trace=record["cases"][i]["trace"]
    old=String(proof.historical_field);new=String(proof.current_field)
    present=filter(k->haskey(trace,k),(old,new))
    isempty(present) && error("Missing historical and current G44 phase fields")
    for key in present
        values,shape=numeric_flat(trace[key])
        shape==(2,) || error("G44 phase requires soil/liner vector of length two")
    end
    length(present)==2 && !isequal(trace[old],trace[new]) && error("Conflicting old/new G44 phase values")
    key=new in present ? new : old
    (;value=trace[key][1],resolved_path=replace(path,old=>key),
      schema_alias=rule.version,schema_proof_sha256=rule.proof_sha256)
end

"""
A contract whose numbers have not yet been frozen (`"values_status": "pending"`, entry values `null`) defines the
record name, metric paths and tolerances only. It is never a regression pass: the comparison stops here with an
explicit error until test/freeze_pending_references.jl has written the values (see ref/README.md, revision R1 gates).
"""
function require_frozen(ref)
    status = String(get(ref, :values_status, "frozen"))
    status == "frozen" || error("Reference values not yet frozen (values_status = $status) for gate $(get(ref, :gate, "?")): " *
                                "run test/freeze_pending_references.jl on a passing reference-host run (test/ref/README.md)")
    nothing
end

function compare_reference(ref, record; io=stdout, record_producer_sha256=nothing)
    require_frozen(ref)
    rows = Any[]
    identities=get(ref,:case_identity_contract,[])
    if !isempty(identities)
        actual=get(record,"cases",[])
        length(actual)==length(identities) || error("Frozen gate case count changed")
        for (i,identity) in enumerate(identities), key in keys(identity)
            isequal(actual[i][key],identity[key]) || error("Frozen case input changed: cases[$i]/$key")
        end
    end
    for entry in ref.entries
        path = String(entry.path)
        row = try
            resolved = reference_entry(ref,record,path;record_producer_sha256)
            comparison = compare_values(entry.value, resolved.value;
                rtol=get(entry,:rtol,get(ref,:rtol,1e-8)),atol=get(entry,:atol,0.))
            metadata=Base.structdiff(resolved,(;value=resolved.value))
            (;path,metadata...,comparison...,message=comparison.pass ? "PASS" : "numerical mismatch")
        catch err
            (;path,pass=false,message=sprint(showerror,err))
        end
        push!(rows,row)
        row.pass || println(io,"REGRESSION MISMATCH | ",path," | ",row)
    end
    isempty(rows) && error("Empty reference is not a passing regression")
    (;pass=all(r.pass for r in rows),compared=length(rows),rows)
end

"Validate two complete reference families without changing the metric contract."
function validate_baseline_pair(published, canonical; historical_sha256)
    published.gate==canonical.gate && published.record==canonical.record || error("Baseline gate/record mismatch")
    canonical.source.baseline_class=="Reference execution 2026-10-11" || error("Wrong canonical baseline origin")
    canonical.source.record_sha256==historical_sha256 || error("Historical record SHA mismatch")
    get(published,:rtol,1e-8)==get(canonical,:rtol,1e-8) || error("Baseline tolerance changed")
    isequal(get(published,:case_identity_contract,[]),get(canonical,:case_identity_contract,[])) || error("Baseline input contract changed")
    length(published.entries)==length(canonical.entries)>0 || error("Baseline metric count changed")
    paths=String[]
    for (p,c) in zip(published.entries,canonical.entries)
        p.path==c.path || error("Baseline metric path/order changed")
        push!(paths,String(p.path))
        get(p,:rtol,get(published,:rtol,1e-8))==get(c,:rtol,get(canonical,:rtol,1e-8)) || error("Baseline relative tolerance changed")
        get(p,:atol,0.)==get(c,:atol,0.) || error("Baseline absolute tolerance changed")
        _,ps=numeric_flat(p.value);_,cs=numeric_flat(c.value)
        ps==cs || error("Baseline metric shape changed")
    end
    length(unique(paths))==length(paths) || error("Duplicate baseline metric path")
    nothing
end

function baseline_file(refdir, item)
    path=String(item.path)
    isabspath(path) && error("Absolute baseline artifact path")
    ".." in splitpath(path) && error("Escaping baseline artifact path")
    full=joinpath(refdir,path)
    bytes=read(full)
    bytes2hex(sha256(bytes))==item.sha256 || error("Baseline artifact SHA mismatch: $path")
    JSON3.read(String(bytes))
end

"Load all-or-nothing approved G1–G17 policy; later gates keep their references."
function load_gate_references(gate; refdir=REF_DIR)
    published=JSON3.read(read(joinpath(refdir,gate*".json"),String))
    gate in ["g$i" for i in 1:17] || return (;required=published,published=nothing,policy=nothing)
    policyfile=joinpath(refdir,"dual_baseline_policy.json")
    # Isolated old comparator fixtures can still exercise the single-family API.
    if !isfile(policyfile) && abspath(refdir)!=abspath(REF_DIR)
        return (;required=published,published=nothing,policy=nothing)
    end
    policy=JSON3.read(read(policyfile,String))
    policy.version=="reference_20261011_dual_v1" && policy.approved==true || error("Unapproved baseline policy")
    policy.required_family=="Reference execution 2026-10-11" || error("Wrong required baseline family")
    Set(String.(keys(policy.gates)))==Set(["g$i" for i in 1:17]) || error("Dual policy requires exactly G1–G17")
    contract=baseline_file(refdir,policy.contract)
    contract.policy_version==policy.version && contract.compatible==true || error("Unqualified historical contracts")
    length(contract.gates)==17 && Set(String(c.gate) for c in contract.gates)==Set(["g$i" for i in 1:17]) || error("Incomplete reviewed historical contracts")
    # Verify the complete set, so deleting or selectively switching a gate fails.
    selected=nothing
    for name in ["g$i" for i in 1:17]
        item=policy.gates[name]
        reviewed=only(filter(c->c.gate==name,contract.gates))
        reviewed.eligible==true || error("Ineligible historical gate")
        reviewed.canonical_reference_sha256==item.canonical.sha256 &&
            reviewed.published_reference_sha256==item.published.sha256 &&
            reviewed.historical_record.sha256==item.historical_record_sha256 || error("Reference outside reviewed historical contract")
        item.published.path==name*".json" || error("Published reference path changed")
        item.canonical.path=="reference_20261011/"*name*".json" || error("Canonical reference path changed")
        p=baseline_file(refdir,item.published);c=baseline_file(refdir,item.canonical)
        p.gate==name || error("Policy gate identity mismatch")
        validate_baseline_pair(p,c;historical_sha256=item.historical_record_sha256)
        name==gate && (selected=(;required=c,published=p,policy))
    end
    selected
end

function compare_gate_references(refs, record; io=stdout, record_producer_sha256=nothing)
    required=compare_reference(refs.required,record;io,record_producer_sha256)
    isnothing(refs.published) && return required
    published=compare_reference(refs.published,record;io=devnull,record_producer_sha256)
    println(io,"Published v0.1.1 comparison | ",refs.required.gate," | ",published.pass ? "PASS" : "DIFFERENCES (non-blocking under approved dual policy)")
    (;required...,baseline_policy=refs.policy.version,
      required_baseline="Reference execution 2026-10-11",published_baseline=published)
end

"""
Owner-approved host reference family (11 November 2026): with POROWAVE_REFERENCE_FAMILY=<name> the gates listed in
`ref/<name>/policy.json` are compared against `ref/<name>/<gate>.json` (SHA-bound in the policy) on the declared host;
the Reference references are still compared and reported, non-blocking. Gates not listed keep their Reference reference.
Returns `nothing` when no family is selected or the gate is not in it.
"""
function host_family_reference(gate; refdir=REF_DIR)
    fam=get(ENV,"POROWAVE_REFERENCE_FAMILY","")
    isempty(fam) && return nothing
    occursin(r"^[a-z0-9_]+$",fam) || error("Invalid reference family name")
    policy=JSON3.read(read(joinpath(refdir,fam,"policy.json"),String))
    policy.family==fam && policy.approved==true || error("Unapproved reference family: $fam")
    startswith(gethostname(),String(policy.host_prefix)) || error("Reference family $fam is valid only on host $(policy.host_prefix)")
    haskey(policy.gates,Symbol(gate)) || return nothing
    item=policy.gates[Symbol(gate)]
    ref=baseline_file(refdir,(;path=fam*"/"*gate*".json",sha256=String(item.sha256)))
    ref.gate==gate || error("Family reference gate identity mismatch")
    (;family=fam,ref,file=joinpath(refdir,fam,gate*".json"))
end

"Compare a just-executed passing gate at its explicit fresh runroot."
function check_gate(gate; runroot, gate_passed, started_unix, refdir=REF_DIR, io=stdout)
    gate_passed || error("Regression cannot accept a failed gate")
    reffile=joinpath(refdir,gate*".json")
    isfile(reffile) || error("Missing mandatory frozen reference: $reffile")
    refs=load_gate_references(gate;refdir)
    fam=host_family_reference(gate;refdir)
    fam===nothing || return check_gate_family(gate,fam,refs;runroot,started_unix,reffile,io)
    ref=refs.required
    ref.gate==gate || error("Frozen gate identity mismatch")
    basename(String(ref.record))==String(ref.record) || error("Gate record must belong to the fresh run directory")
    provenance=JSON3.read(read(joinpath(runroot,"provenance.json"),String))
    gate in String.(provenance.selected) || error("Gate not selected in fresh provenance")
    file=joinpath(runroot,String(ref.record))
    isfile(file) || error("Missing fresh gate record: $file")
    mtime(file) >= started_unix-1 || error("Gate record predates execution: $file")
    producer=get(get(provenance,:source_sha256,Dict()),"test/interface_power_runs.jl",nothing)
    result=compare_gate_references(refs,JSON3.read(read(file,String));io,record_producer_sha256=producer)
    requiredfile=isnothing(refs.policy) ? reffile : joinpath(refdir,"reference_20261011",gate*".json")
    receipt=(;gate,result...,reference_sha256=bytes2hex(sha256(read(requiredfile))),
             published_reference_sha256=bytes2hex(sha256(read(reffile))),
             fresh_record_sha256=bytes2hex(sha256(read(file))),runroot)
    open(joinpath(runroot,gate*"_regression.json"),"w") do out
        JSON3.pretty(out,receipt)
    end
    result.pass || error("$gate numerical regression failed; see mismatch table")
    receipt
end

"Host-family comparison: the family reference is required; the Reference reference(s) are compared and reported only."
function check_gate_family(gate,fam,refs;runroot,started_unix,reffile,io=stdout)
    ref=fam.ref
    basename(String(ref.record))==String(ref.record) || error("Gate record must belong to the fresh run directory")
    provenance=JSON3.read(read(joinpath(runroot,"provenance.json"),String))
    gate in String.(provenance.selected) || error("Gate not selected in fresh provenance")
    file=joinpath(runroot,String(ref.record))
    isfile(file) || error("Missing fresh gate record: $file")
    mtime(file) >= started_unix-1 || error("Gate record predates execution: $file")
    producer=get(get(provenance,:source_sha256,Dict()),"test/interface_power_runs.jl",nothing)
    record=JSON3.read(read(file,String))
    result=compare_reference(ref,record;io,record_producer_sha256=producer)
    reference=try
        b=compare_gate_references(refs,record;io=devnull,record_producer_sha256=producer); (;pass=b.pass)
    catch err
        (;pass=false,error=sprint(showerror,err))
    end
    println(io,"Reference reference comparison | ",gate," | ",reference.pass ? "PASS" : "DIFFERENCES (non-blocking under reference family $(fam.family))")
    receipt=(;gate,result...,reference_family=fam.family,reference_sha256=bytes2hex(sha256(read(fam.file))),
             reference_reference_comparison=reference,published_reference_sha256=bytes2hex(sha256(read(reffile))),
             fresh_record_sha256=bytes2hex(sha256(read(file))),runroot)
    open(joinpath(runroot,gate*"_regression.json"),"w") do out
        JSON3.pretty(out,receipt)
    end
    result.pass || error("$gate numerical regression failed against reference family $(fam.family); see mismatch table")
    receipt
end

function check_liner(reffile, freshfile; io=stdout)
    ref=JSON3.read(read(reffile,String));fresh=JSON3.read(read(freshfile,String))
    String(fresh.variant)==String(ref.variant) || error("Liner variant mismatch")
    for name in ("R","hyd_wall","mode_normalisation")
        isequal(ref[name],fresh[name]) || error("Liner input changed: $name")
    end
    for section in ("soil","liner"), name in keys(ref[section])
        isequal(ref[section][name],fresh[section][name]) || error("Liner input changed: $section/$name")
    end
    Set(keys(fresh.cases))==Set(keys(ref.cases)) || error("Liner case set mismatch")
    rows=Any[]
    for key in sort(collect(keys(ref.cases)))
        baseline=ref.cases[key]; candidate=fresh.cases[key]
        haskey(candidate,:error) && error("Fresh liner solve failed: $key")
        for name in ("hR","LR","interface","dr_wall","dofs")
            isequal(baseline[name],candidate[name]) || error("Liner case input changed: $key/$name")
        end
        for name in ("omega","k")
            compare_values(baseline[name],candidate[name];rtol=1e-12).pass || error("Liner frequency/loading changed: $key/$name")
        end
        for quantity in ("N","M","p","stt","ur")
            a=baseline[quantity];b=candidate[quantity]
            # Preserve both real and imaginary values and all17modal coefficients.
            va,sa=numeric_flat(a);vb,sb=numeric_flat(b)
            sa==sb==(17,2) || error("Expected17complex coefficients for $key/$quantity")
            ra=ComplexF64[a1[1]+im*a1[2] for a1 in a]
            rb=ComplexF64[b1[1]+im*b1[2] for b1 in b]
            delta=abs.(rb-ra); peak=maximum(abs,ra); l2=norm(ra)
            passed=maximum(delta)<=1e-7*peak && norm(delta)<=1e-7*l2
            row=(;case=String(key),quantity,pass=passed,absolute_max=maximum(delta),
                fixed_coefficient_peak=peak,relative_max=peak==0 ? nothing : maximum(delta)/peak,
                fixed_coefficient_L2=l2,relative_L2=l2==0 ? nothing : norm(delta)/l2)
            push!(rows,row)
            passed || println(io,"LINER MISMATCH | ",key," | ",quantity," | ",row)
        end
    end
    (;pass=all(r.pass for r in rows),cases=length(ref.cases),rows,
      reference_sha256=bytes2hex(sha256(read(reffile))),fresh_sha256=bytes2hex(sha256(read(freshfile))),
      convention="exp(-i omega t),exp(+i n theta),n=-8..8; fixed per-field coefficient peak/L2; zero field exact")
end
end
