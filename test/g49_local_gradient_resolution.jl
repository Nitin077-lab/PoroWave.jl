include("common.jl")
include("local_gradient_resolution_runs.jl")

records=Any[]
@testset "G49 locally resolved raw hydraulic gradient" begin
    # Fixed before execution: demonstrate reduction on two meshes. Target is
    # <1% for wall-band raw gradient and strong momentum in BOTH norms, with
    # <1% primary pressure/relative motion and physical active-power defects.
    for h in (.00078125,.000390625)
        nt=64;nl=8;id="N64_local_h$(h)_L8_far0.125"
        base=hydraulic_fixture(nt,.0125,:relative;liner_elements=nl,far_max=.125)
        radii=local_gradient_radii(h;liner_elements=nl)
        mesh=P.polar_mesh(;radii,Nth=nt,mats=vcat(fill(2,nl),fill(1,length(radii)-1-nl)))
        dm=P.curved_conservative_dofs(mesh,base.mats)
        f=merge(base,(;mesh,dm,h,variables=:conservative,case_id=id,interface_reference=true,
            observation_nqs=(3,5,7),gradient_endpoint_reference=true))
        println("START_CASE ",id," dofs=",dm.n," soil_layers=",length(radii)-1-nl);flush(stdout)
        ref=hydraulic_request(f);run=curved_hydraulic_solve(f,ref;nq=5)
        m5=hydraulic_metrics(f,run,ref,5;sampler=curved_hydraulic_sample,save_prefix="g49")
        m7=hydraulic_metrics(f,run,ref,7;sampler=curved_hydraulic_sample,save_prefix="g49")
        endpoints=gradient_endpoints(f,run,ref)
        mech=curved_hydraulic_mechanics(f,run,ref;nq=7)
        trace=interface_power_observe(f,run,ref;nq=7)
        fixedDarcy=5.263855775739199e-7
        ip=100abs(real(mech.raw_interface_power_sum_W_per_m))/fixedDarcy
        op=100abs(real(mech.physical_outer_complex_power_W_per_m)-mech.Darcy_average_W_per_m)/fixedDarcy
        primary=all(m7[r][fld][norm]<1 for r in ("all_soil","fixed_wall_band") for fld in ("pressure_induced","relative_vector_induced") for norm in ("L2_percent","maximum_percent"))
        wall=all(m7["fixed_wall_band"][fld][norm]<1 for fld in ("total_pressure_gradient","strong_fluid_momentum") for norm in ("L2_percent","maximum_percent"))
        ep=endpoints["fixed_wall_band"];endpass=ep.raw_total_gradient_percent<1 && ep.strong_momentum_induced_scale_percent<1
        result=(;id,h,nt,dofs=dm.n,radial_faces=radii,metrics5=m5,metrics7=m7,endpoints,mechanics=mech,trace,linear_solver=run.diagnostics,
            interface_active_percent_fixed_Darcy=ip,outer_active_percent_fixed_Darcy=op,fixed_Darcy_W_per_m=fixedDarcy,
            primary_targets=primary,wall_gradient_and_momentum_targets=wall,endpoint_targets=endpass,
            combined_scoped_targets=primary && wall && endpass && ip<1 && op<1)
        push!(records,result)
        save_result("g49_local_gradient_resolution",(;cases=records,
            scope="Same linear full-inertia harmonic annulus and Q9/RT1/DGQ1 spaces, locally refined radial mesh. Gradient and momentum are raw broken fields. A scoped resolution result is not a new universal material law, general stability proof, transient wave or tunnel qualification."))
        println("RESULT_CASE ",id," wall=",m7["fixed_wall_band"]," endpoint=",ep," targets=",result.combined_scoped_targets);flush(stdout)
        @test run.diagnostics["backward_error"]<1e-9
        @test mech.bonded_U_jump_m<1e-15
    end
end
