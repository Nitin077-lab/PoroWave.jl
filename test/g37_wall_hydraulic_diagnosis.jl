include("common.jl")
include("annulus_hydraulic_runs.jl")
records=Any[];reference_cache=Dict{Tuple{Int,Float64},Any}()
@testset "M1.H01 wall hydraulic diagnosis execution and reference integrity" begin
    cases=((32,.05,:absolute),(32,.05,:relative),(32,.025,:relative),(32,.0125,:relative),(64,.05,:relative),(128,.05,:relative))
    for (nt,h,variables) in cases
        f=hydraulic_fixture(nt,h,variables)
        ref=get!(reference_cache,(nt,h)) do;hydraulic_request(f);end
        @test maximum(values(ref.data.audit.boundary_relative))<1e-25
        run=hydraulic_solve(f,ref);metrics=Dict{String,Any}()
        for nq in (3,5);metrics[string(nq)]=hydraulic_metrics(f,run,ref,nq);end
        row=(;nt,h,variables,quadrature_metrics=metrics,linear_solver=run.diagnostics,dofs=run.nred,
            reference_file=ref.output,status="diagnostic completed; field criteria stored separately, no whole-solver acceptance")
        push!(records,row)
        v=metrics["3"]["fixed_wall_band"]
        println("N=",nt," h=",h," ",variables," p=",v["pressure_induced"]," rel=",v["relative_vector_induced"]," tangential=",v["spurious_tangential_relative"]);flush(stdout)
        save_result("g37_wall_hydraulic_diagnosis",Dict("cases"=>records,"scope"=>"Same continuous Q9/Q1 spaces, exact-variable conditioning versus radial/angular refinement. Diagnostic execution PASS does not imply pressure/flow qualification."))
        @test run.diagnostics["backward_error"]<1e-9
    end
    # Hold geometry, spaces, constraints and the 5x5 observer fixed; vary only assembly.
    f=hydraulic_fixture(32,.05,:relative);ref=reference_cache[(32,.05)]
    qrecords=Any[]
    for assembly_nq in (3,5,7)
        run=hydraulic_solve(f,ref;nq=assembly_nq)
        metrics=hydraulic_metrics(f,run,ref,5)
        push!(qrecords,(;assembly_nq,observation_nq=5,metrics,linear_solver=run.diagnostics))
        save_result("g37_assembly_quadrature_sensitivity",Dict("cases"=>qrecords,
            "scope"=>"Fixed N32,h0.05 continuous Q9/Q1 relative-variable mesh; only assembly quadrature changes."))
        @test run.diagnostics["backward_error"]<1e-9
        println("assembly_nq=",assembly_nq," wall=",metrics["fixed_wall_band"]["relative_vector_induced"]);flush(stdout)
    end
end
