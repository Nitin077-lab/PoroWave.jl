include("common.jl")
include("annulus_hydraulic_runs.jl")
include("radial_hydraulic_runs.jl")
records=Any[];refs=Dict{Float64,Any}()
@testset "M1.H02 exact radial geometry hydraulic topology experiment" begin
    for h in (.05,.025,.0125)
        for fluid in (:relative,:flux),pressure in (:continuous,:discontinuous)
            f=radial_hydraulic_fixture(h;fluid,pressure)
            ref=get!(refs,h) do;radial_hydraulic_reference(f);end
            run=radial_hydraulic_solve(f,ref);o=radial_hydraulic_observe(f,run,ref)
            row=(;h,fluid,pressure,dofs=run.nred,metrics=o.metrics,closure=o.closure,linear_solver=run.diagnostics,
                scope="Exact cylindrical radial geometry only; diagnostic, not full2D RT1 or whole-tunnel acceptance.")
            push!(records,row);println(row);flush(stdout)
            save_result("g38_radial_hydraulic_topology",Dict("cases"=>records,"scope"=>"Independent1D radial weak discretization, same physical liner/soil. Normal relative displacement vs weighted radial flux; continuous vs discontinuous P1 pressure. Field criteria separate from diagnostic completion."))
            @test run.diagnostics["backward_error"]<1e-9
            if pressure==:discontinuous;@test o.closure.relative_percent<1e-6;end
        end
    end
end
