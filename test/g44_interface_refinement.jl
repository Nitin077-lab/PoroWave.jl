include("common.jl")
include("annulus_hydraulic_runs.jl")
include("curved_hydraulic_runs.jl")
include("interface_power_runs.jl")

# Fixed before the study: prior N64,h=.025,nliner=2 independent volume Darcy.
const FIXED_DARCY=5.263855775739199e-7
records=Any[]
cases=[(64,.025,2,.5),(64,.025,4,.5),(64,.025,8,.5),(64,.025,16,.5),
       (32,.025,8,.5),(128,.025,8,.5),(64,.0125,8,.5),(64,.025,8,.125)]
@testset "M4.I01 independent soil liner angular refinement" begin
    for (nt,h,nl,far) in cases
        id="N$(nt)_h$(h)_L$(nl)_far$(far)"
        println("START_CASE ",id);flush(stdout)
        f=merge(curved_hydraulic_fixture(nt,h;liner_elements=nl,far_max=far),(;case_id=id,interface_reference=true))
        reference=hydraulic_request(f);run=curved_hydraulic_solve(f,reference;nq=5)
        metrics=hydraulic_metrics(f,run,reference,5;sampler=curved_hydraulic_sample,save_prefix="g44")
        mechanics=curved_hydraulic_mechanics(f,run,reference;nq=7)
        trace=interface_power_observe(f,run,reference;nq=7)
        powerpercent=100abs(real(mechanics.raw_interface_power_sum_W_per_m))/FIXED_DARCY
        outerpercent=100abs(real(mechanics.physical_outer_complex_power_W_per_m)-mechanics.Darcy_average_W_per_m)/FIXED_DARCY
        record=(;id,nt,h,liner_elements=nl,far_max=far,metrics,mechanics,trace,
            interface_active_power_percent_fixed_Darcy=powerpercent,outer_active_power_percent_fixed_Darcy=outerpercent,
            fixed_Darcy_W_per_m=FIXED_DARCY,linear_solver=run.diagnostics)
        push!(records,record)
        save_result("g44_interface_refinement",(;cases=records,
            acceptance="Diagnostic execution only. Physical target: raw interface and outer active-power defects below1% of FIXED Darcy; individual traction and pressure/flow peak and L2 also reported. This sweep does not certify broader solver qualification."))
        println("RESULT_CASE ",id," power_percent=",powerpercent," traction_L2=",trace.traction_L2_percent,
            " traction_parts=",trace.power_error_from_traction_W_per_m," velocity_parts=",trace.power_error_from_velocity_W_per_m);flush(stdout)
        @test run.diagnostics["backward_error"]<1e-9
        @test mechanics.bonded_U_jump_m<1e-15
        @test maximum(abs,trace.decomposition_remainder_W_per_m)<1e-10
        @test maximum(abs,trace.raw_complex_power_W_per_m-[mechanics.soil_interface_raw_complex_power_W_per_m,mechanics.liner_interface_raw_complex_power_W_per_m])<1e-9
        if nl==2 && nt==64 && h==.025
            @test isapprox(powerpercent,9.20964871060469;rtol=2e-5)
        end
    end
end
