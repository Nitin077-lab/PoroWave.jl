include("common.jl")
include("annulus_hydraulic_runs.jl")
include("curved_hydraulic_runs.jl")
records=Any[]
@testset "M1.H04 curved conservative bonded-liner hydraulic diagnosis" begin
    for (nt,h) in ((32,.05),(32,.025),(32,.0125),(64,.05),(64,.025))
        f=curved_hydraulic_fixture(nt,h);ref=hydraulic_request(f)
        @test maximum(values(ref.data.audit.boundary_relative))<1e-25
        run=curved_hydraulic_solve(f,ref);metrics=hydraulic_metrics(f,run,ref,5;sampler=curved_hydraulic_sample,save_prefix="g41")
        balance=P.curved_conservative_balance(f.mesh,f.dm,run.x,f.mats;ps=f.m.G,nq=7)
        row=(;nt,h,assembly_nq=5,observation_nq=5,balance_nq=7,dofs=run.nred,metrics,balance,
            linear_solver=run.diagnostics,scope="Experimental isoparametric Q9/RT1/reference-scalar DGQ1 with bonded elastic liner. Separate per-field criteria; stability and physical traction acceptance remain open.")
        push!(records,row);save_result("g41_curved_lined_hydraulics",Dict("cases"=>records))
        println("CURVED N=",nt," h=",h," wall=",metrics["fixed_wall_band"]["relative_vector_induced"]," closure=",balance.closure);flush(stdout)
        @test run.diagnostics["backward_error"]<1e-9
        @test maximum(q.absolute_8_12_difference_m2 for q in run.diagnostics["outer_flux_projection"])<1e-18
        @test maximum(abs,balance.defect)<1e-12
        @test balance.face_jump<1e-17
        @test metrics["interface_raw_trace"].maximum_normal_relative_m<1e-17
    end
end
