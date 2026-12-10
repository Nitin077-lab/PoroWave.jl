include("common.jl")
include("annulus_hydraulic_runs.jl")
include("curved_hydraulic_runs.jl")
include("interface_power_runs.jl")
const FIXED_DARCY=5.263855775739199e-7
records=Any[]
# Resolve the soil hydraulic layer with uniform radial refinement to r=3m,
# independently check angular resolution, and resolve the far soil as well.
# The slow-mode decay length is approximately .10636m; no field fitting.
cases=[(64,.00625,8,.125),(64,.003125,8,.125),(128,.00625,8,.125)]
@testset "M4.I02 resolved soil traction phase and physical power" begin
    for (nt,h,nl,far) in cases
        id="N$(nt)_h$(h)_L$(nl)_far$(far)";println("START_CASE ",id);flush(stdout)
        f=merge(curved_hydraulic_fixture(nt,h;liner_elements=nl,far_max=far),(;case_id=id,interface_reference=true))
        ref=hydraulic_request(f);run=curved_hydraulic_solve(f,ref;nq=5)
        metrics=hydraulic_metrics(f,run,ref,5;sampler=curved_hydraulic_sample,save_prefix="g45")
        mech=curved_hydraulic_mechanics(f,run,ref;nq=7);trace=interface_power_observe(f,run,ref;nq=7)
        trace9=interface_power_observe(f,run,ref;nq=9)
        ip=100abs(real(mech.raw_interface_power_sum_W_per_m))/FIXED_DARCY
        op=100abs(real(mech.physical_outer_complex_power_W_per_m)-mech.Darcy_average_W_per_m)/FIXED_DARCY
        tq=100abs(real(sum(trace9.raw_complex_power_W_per_m)-sum(trace.raw_complex_power_W_per_m)))/FIXED_DARCY
        hydraulic_ok=all(metrics[r][field][norm]<1 for r in ("all_soil","fixed_wall_band") for field in ("pressure_induced","relative_vector_induced") for norm in ("L2_percent","maximum_percent"))
        scoped_targets_met=ip<1 && op<1 && maximum(trace.traction_L2_percent)<1 && maximum(trace.traction_sampled_maximum_percent)<1 && tq<.1 && hydraulic_ok
        push!(records,(;id,nt,h,liner_elements=nl,far_max=far,metrics,mechanics=mech,trace,trace9,linear_solver=run.diagnostics,
            interface_active_power_percent_fixed_Darcy=ip,outer_active_power_percent_fixed_Darcy=op,
            interface_7_9_sampling_difference_percent_fixed_Darcy=tq,fixed_Darcy_W_per_m=FIXED_DARCY,scoped_targets_met))
        save_result("g45_interface_resolution",(;cases=records,scope="Single harmonic radial annulus. All reported targets must be considered with independent reference/precision checks; no general/transient energy acceptance."))
        println("RESULT_CASE ",id," interface_percent=",ip," outer_percent=",op," sampling_percent=",tq," targets=",scoped_targets_met);flush(stdout)
        @test run.diagnostics["backward_error"]<1e-9
        @test mech.bonded_U_jump_m<1e-15
        @test maximum(abs,trace.decomposition_remainder_W_per_m)<1e-10
        @test isfinite(ip) && isfinite(op)
    end
end
