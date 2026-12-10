module PoroWaveMUMPSExt
using PoroWave, MUMPS, LinearAlgebra, SparseArrays
struct DirectFactor
    handle::MUMPS.Mumps
end
function check_status(m,phase)
    m.infog[1]==0 || error("MUMPS $phase INFOG(1:2)=$(m.infog[1:2]); no fallback")
end
PoroWave.factor_backend(::Val{:mumps},A,diagnostics)=mumps_factor(A,diagnostics,2)
PoroWave.factor_backend(::Val{:mumps_general},A,diagnostics)=mumps_factor(A,diagnostics,0)
function mumps_factor(A,diagnostics,sym)
    eltype(A)===ComplexF64 || throw(ArgumentError("MUMPS backend currently requires ComplexF64"))
    # Ordinary transpose: the Biot/PML operator is not Hermitian.
    defect=norm(A-transpose(A),Inf)/max(norm(A,Inf),floatmin(Float64))
    isfinite(defect) && (sym==0 || defect<=100eps(Float64)) || error("Reduced matrix is not complex symmetric: $defect")
    m=MUMPS.Mumps{ComplexF64}(sym;backend=MUMPS.Sequential())
    try
        MUMPS.suppress_display!(m)
        # Allocation headroom only: no pivot tolerance, ordering, rank or
        # refinement change. An explicit failed-run retry is managed outside
        # this backend; there is no silent loop or fallback.
        workspace=get(ENV,"POROWAVE_MUMPS_WORKSPACE_PERCENT","")
        if !isempty(workspace)
            percent=tryparse(Int,workspace)
            percent!==nothing && 0<=percent<=1000 || throw(ArgumentError("Invalid MUMPS workspace percent"))
            MUMPS.set_icntl!(m,14,percent;displaylevel=0)
        end
        for (i,v) in ((7,5),(10,0),(22,0),(24,0),(28,1),(35,0),(47,0),(48,0))
            MUMPS.set_icntl!(m,i,v;displaylevel=0)
        end
        # MUMPS.jl copies the selected triangle (SYM2) or all entries (SYM0);
        # unsafe=true avoids an unnecessary deepcopy of the full CSC first.
        MUMPS.associate_matrix!(m,A;unsafe=true)
        before=PoroWave.solver_memory();start=time()
        PoroWave.factor_phase(:mumps,:factor)
        try
            MUMPS.mumps_factorize!(m)
        finally
            PoroWave.factor_phase(:mumps,:after_factor)
        end
        if m.infog[1]!=0
            failure=Dict("phase"=>"factorization","icntl14"=>Int(m.icntl[14]),
                "infog"=>collect(m.infog),"rinfog"=>collect(m.rinfog),
                "elapsed_s"=>time()-start,"process_memory"=>PoroWave.solver_memory())
            diagnostics===nothing || merge!(diagnostics,failure)
            dir=get(ENV,"POROWAVE_RESULTS","")
            isempty(dir) || PoroWave.write_json(joinpath(dir,"mumps_factor_failure_$(time_ns()).json"),failure)
        end
        check_status(m,"factorization")
        m.infog[7]==5 || error("METIS was requested but not used: INFOG(7)=$(m.infog[7])")
        diagnostics===nothing || merge!(diagnostics,Dict("backend"=>"mumps","sym"=>Int(m.sym),
            "factor_seconds"=>time()-start,"factor_memory_before"=>before,
            "factor_memory_after"=>PoroWave.solver_memory(),"matrix_n"=>size(A,1),
            "matrix_nnz"=>nnz(A),"transpose_symmetry_defect"=>defect,
            "ordering"=>"METIS","workspace_percent"=>Int(m.icntl[14]),"MUMPS_jl_version"=>string(pkgversion(MUMPS)),
            "mumps_infog"=>collect(m.infog),"mumps_rinfog"=>collect(m.rinfog),
            "factor_entries"=>m.infog[29]<0 ? -Int64(m.infog[29])*1000000 : Int64(m.infog[29]),
            "factor_entries_definition"=>"MUMPS INFOG29 full-rank effective stored factor entries; negative values reported in millions, so rounded",
            "factorization"=>(sym==2 ? "complex symmetric LDL^T" : "complex nonsymmetric LU")*"; no conjugation/compression/out-of-core"))
        DirectFactor(m)
    catch
        MUMPS.finalize!(m)
        rethrow()
    end
end
function PoroWave.backend_solve(F::DirectFactor,b)
    x=similar(b)
    MUMPS.mumps_solve!(x,F.handle,b);check_status(F.handle,"solve")
    all(isfinite,x) || error("MUMPS produced a nonfinite solution")
    x
end
PoroWave.release_backend(F::DirectFactor)=MUMPS.finalize!(F.handle)

# Opt-in reuse of the symbolic analysis across solves with one reduced pattern (PoroWave.SolveCache; revision R1,
# Dec 2026). The instance stays in the cache; only the numerical factorization (MUMPS JOB=2) is repeated.
struct CachedFactor
    handle::MUMPS.Mumps
end
function PoroWave.factor_backend_cached(::Val{:mumps},cache,A,diagnostics)
    h=cache.handle
    if h isa MUMPS.Mumps && cache.handle_build==cache.builds && h.n==size(A,1)
        defect=norm(A-transpose(A),Inf)/max(norm(A,Inf),floatmin(Float64))
        isfinite(defect) && defect<=100eps(Float64) || error("Reduced matrix is not complex symmetric: $defect")
        start=time()
        MUMPS.associate_matrix!(h,A;unsafe=true)
        h.job=MUMPS.ANALYZE                      # analysed state: mumps_factorize! runs the factorization only
        PoroWave.factor_phase(:mumps,:factor)
        try
            MUMPS.mumps_factorize!(h)
            check_status(h,"factorization (reused analysis)")
        catch
            MUMPS.finalize!(h);cache.handle=nothing        # never keep a failed instance
            rethrow()
        finally
            PoroWave.factor_phase(:mumps,:after_factor)
        end
        cache.factor_reuses+=1
        diagnostics===nothing || merge!(diagnostics,Dict("backend"=>"mumps","analysis_reused"=>true,
            "factor_seconds"=>time()-start,"matrix_n"=>size(A,1),"matrix_nnz"=>nnz(A),"transpose_symmetry_defect"=>defect,
            "mumps_infog"=>collect(h.infog),"mumps_rinfog"=>collect(h.rinfog)))
        return CachedFactor(h)
    end
    h isa MUMPS.Mumps && MUMPS.finalize!(h)
    cache.handle=nothing
    F=mumps_factor(A,diagnostics,2)
    cache.handle=F.handle;cache.handle_build=cache.builds
    CachedFactor(F.handle)
end
function PoroWave.backend_solve(F::CachedFactor,b)
    x=similar(b)
    MUMPS.mumps_solve!(x,F.handle,b);check_status(F.handle,"solve")
    all(isfinite,x) || error("MUMPS produced a nonfinite solution")
    x
end
PoroWave.release_backend_cached(F::CachedFactor)=nothing
PoroWave.release_cached_handle(h::MUMPS.Mumps)=MUMPS.finalize!(h)
end
