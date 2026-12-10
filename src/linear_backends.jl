"Explicit opt-in backend loading; default UMFPACK does not load optional libraries."
function load_solver_backend(backend::Symbol)
    backend in (:umfpack,:mumps) || throw(ArgumentError("Unknown linear backend: $backend"))
    if backend===:mumps && Base.get_extension(@__MODULE__,:PoroWaveMUMPSExt)===nothing
        try
            Base.require(Base.PkgId(Base.UUID("55d2b088-9f4e-11e9-26c0-150b02ea6a46"),"MUMPS"))
        catch err
            throw(ArgumentError("backend=mumps requires optional MUMPS.jl 1.7 in the active environment: $(sprint(showerror,err))"))
        end
        Base.get_extension(@__MODULE__,:PoroWaveMUMPSExt)===nothing && error("MUMPS extension did not load")
    end
    nothing
end

"Linux process memory witnesses; VmHWM is cumulative, never labelled factor-only peak."
function solver_memory()
    Sys.islinux() || return Dict{String,Any}()
    out=Dict{String,Any}()
    for line in eachline("/proc/self/status")
        startswith(line,"VmRSS:") && (out["RSS_bytes"]=1024parse(Int,split(line)[2]))
        startswith(line,"VmHWM:") && (out["process_HWM_bytes"]=1024parse(Int,split(line)[2]))
    end
    out
end

"Optional external RSS sampler phase marker; no file I/O unless explicitly requested."
function factor_phase(backend,phase)
    path=get(ENV,"POROWAVE_FACTOR_PHASE","");isempty(path) && return nothing
    tmp=path*".partial"
    open(tmp,"w") do io
        println(io,getpid(),"\t",backend,"\t",phase,"\t",time())
    end
    mv(tmp,path;force=true)
    nothing
end

function factor_backend(::Val{:umfpack},A,diagnostics)
    before=diagnostics===nothing ? nothing : solver_memory();start=time()
    factor_phase(:umfpack,:factor)
    F=try
        lu(A)
    finally
        factor_phase(:umfpack,:after_factor)
    end
    diagnostics===nothing || merge!(diagnostics,Dict("backend"=>"umfpack",
        "factor_seconds"=>time()-start,"factor_memory_before"=>before,
        "factor_memory_after"=>solver_memory(),"matrix_n"=>size(A,1),"matrix_nnz"=>nnz(A),
        "umfpack_info"=>copy(F.info),
        "factor_entries"=>F.info[44]+F.info[45]-size(A,1),
        "factor_entries_definition"=>"UMFPACK LNZ+UNZ-n: diagonal counted once; excludes explicit zeros; C Info indices43,44"))
    F
end
backend_solve(F,b)=F\b
release_backend(F)=nothing
