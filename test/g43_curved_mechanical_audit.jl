include("common.jl")
include("annulus_hydraulic_runs.jl")
include("curved_hydraulic_runs.jl")
records=Any[]
@testset "M1.H05 curved mechanics and quadrature diagnosis" begin
    for (nt,h,qrules) in ((32,.05,(5,7)),(64,.025,(5,)))
        f=curved_hydraulic_fixture(nt,h);ref=hydraulic_request(f)
        for assembly_nq in qrules
            run=curved_hydraulic_solve(f,ref;nq=assembly_nq)
            metrics=hydraulic_metrics(f,run,ref,5;sampler=curved_hydraulic_sample,save_prefix="g43_q$(assembly_nq)")
            mechanics=curved_hydraulic_mechanics(f,run,ref;nq=7)
            push!(records,(;nt,h,assembly_nq,metrics,mechanics,linear_solver=run.diagnostics))
            save_result("g43_curved_mechanical_audit",Dict("cases"=>records,"acceptance"=>"Execution/bond checks only; raw traction and physical power accuracy remain separately reported, never inferred from discrete reaction identity."))
            println("MECHANICS N=",nt," h=",h," nq=",assembly_nq," ",mechanics);flush(stdout)
            @test run.diagnostics["backward_error"]<1e-9
            @test mechanics.bonded_U_jump_m<1e-15
            @test isfinite(mechanics.physical_dissipation_relative)
        end
    end
end
