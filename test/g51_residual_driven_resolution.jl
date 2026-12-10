include("common.jl")
include("local_gradient_resolution_runs.jl")
using SHA

# One measured residual-driven mesh step, followed by a fresh independent
# continuum comparison. No continuum error/phase samples select the mesh.
# The declared benchmark scaling remains fixed, including when mesh changes.
@testset "G51 whole-domain residual-driven gradient resolution" begin
    seedroot=ENV["POROWAVE_G49_SEED"]
    strip(read(joinpath(seedroot,"exit_status"),String))=="0" || error("seed solve incomplete")
    seedrecord=JSON3.read(read(joinpath(seedroot,"results/g49_local_gradient_resolution.json"),String))
    seed=last(seedrecord.cases);seed.h==.000390625 || error("unexpected seed mesh")
    seedfile=joinpath(seedroot,"results/curved_solution_$(seed.id)_assembly5.json")
    state=JSON3.read(read(seedfile,String));x=ComplexF64[complex(v[1],v[2]) for v in state.x]
    nt=64;nl=8;matsbase=hydraulic_fixture(nt,.0125,:relative;liner_elements=nl,far_max=.125)
    oldr=Float64.(seed.radial_faces)
    oldmesh=P.polar_mesh(;radii=oldr,Nth=nt,mats=vcat(fill(2,nl),fill(1,length(oldr)-1-nl)))
    olddm=P.curved_conservative_dofs(oldmesh,matsbase.mats);length(x)==olddm.n || error("seed DOF mismatch")
    oldf=merge(matsbase,(;mesh=oldmesh,dm=olddm,variables=:conservative))
    omega=2pi;m=oldf.m;d=omega^2*m.tau*m.rho_f/m.n+im*omega*m.rho_f*m.g/m.kD
    ringmax=zeros(length(oldr)-1);counts=zeros(Int,length(ringmax))
    for e in axes(oldmesh.E,2)
        oldmesh.mat[e]==1 || continue
        ring=div(e-1,nt)+1
        for (xi,eta,w) in P.gauss2d(7)
            s=curved_hydraulic_sample(oldf,x,e,xi,eta,w)
            residual=norm(s.gradp-omega^2*m.rho_f*s.U-d*s.relative)
            ringmax[ring]=max(ringmax[ring],residual);counts[ring]+=1
        end
    end
    newr=copy(oldr[1:nl+1]);subdivisions=ones(Int,length(ringmax));budgets=zeros(length(ringmax))
    for ring in nl+1:length(ringmax)
        # Same physical wall band, fixed declared scales, 30% margin below1%.
        scale=oldr[ring]<2.05-1e-10 ? 1.3748707314448385 : 2.841988259813852
        budget=.007scale;budgets[ring]=budget
        n=ringmax[ring]<=budget ? 1 : 2^ceil(Int,log2(ringmax[ring]/budget))
        n=min(n,8);subdivisions[ring]=n
        append!(newr,collect(range(oldr[ring],oldr[ring+1];length=n+1))[2:end])
    end
    @test sum(subdivisions)>length(subdivisions)
    id="N64_residual_adapt_v1_L8";mesh=P.polar_mesh(;radii=newr,Nth=nt,mats=vcat(fill(2,nl),fill(1,length(newr)-1-nl)))
    dm=P.curved_conservative_dofs(mesh,matsbase.mats)
    dm.n<700000 || error("declared 700000 DOF resource limit exceeded")
    f=merge(matsbase,(;mesh,dm,h=minimum(diff(newr[nl+1:end])),variables=:conservative,case_id=id,
        interface_reference=true,observation_nqs=(3,5,7),gradient_endpoint_reference=true))
    save_result("g51_mesh_decision",(;seed_solution_sha256=bytes2hex(sha256(read(seedfile))),seed_id=String(seed.id),
        oldr,newr,ringmax_Pa_per_m=ringmax,budgets_Pa_per_m=budgets,subdivisions,samples_per_ring=counts,
        dofs=dm.n,method="Indicator is raw fluid-momentum residual on saved FE state; no exact continuum samples or fitted constitutive coefficients. First-order residual reduction motivates dyadic subdivision, but actual new errors must be checked. This is not a guaranteed a posteriori error bound."))
    println("START_CASE ",id," dofs=",dm.n," soil_layers=",length(newr)-1-nl);flush(stdout)
    ref=hydraulic_request(f);run=curved_hydraulic_solve(f,ref;nq=5);GC.gc()
    m5=hydraulic_metrics(f,run,ref,5;sampler=curved_hydraulic_sample,save_prefix="g51")
    m7=hydraulic_metrics(f,run,ref,7;sampler=curved_hydraulic_sample,save_prefix="g51",save_raw=false)
    endpoints=gradient_endpoints(f,run,ref);mech=curved_hydraulic_mechanics(f,run,ref;nq=7)
    trace=interface_power_observe(f,run,ref;nq=7);fixedDarcy=5.263855775739199e-7
    ip=100abs(real(mech.raw_interface_power_sum_W_per_m))/fixedDarcy
    op=100abs(real(mech.physical_outer_complex_power_W_per_m)-mech.Darcy_average_W_per_m)/fixedDarcy
    fields=("pressure_induced","relative_vector_induced","total_pressure_gradient","strong_fluid_momentum")
    rawpass=all(m7[r][fld][norm]<1 for r in ("all_soil","fixed_wall_band") for fld in fields for norm in ("L2_percent","maximum_percent"))
    endpass=all(getproperty(endpoints[r],field)<1 for r in ("all_soil","fixed_wall_band") for field in (:pressure_induced_percent,:raw_total_gradient_percent,:strong_momentum_induced_scale_percent))
    tractionpass=maximum(trace.traction_L2_percent)<1 && maximum(trace.traction_sampled_maximum_percent)<1
    record=(;id,nt,dofs=dm.n,radial_faces=newr,metrics5=m5,metrics7=m7,endpoints,mechanics=mech,trace,
        linear_solver=run.diagnostics,interface_active_percent_fixed_Darcy=ip,outer_active_percent_fixed_Darcy=op,
        fixed_Darcy_W_per_m=fixedDarcy,raw_field_targets=rawpass,endpoint_targets=endpass,traction_targets=tractionpass,
        combined_scoped_targets=rawpass && endpass && tractionpass && ip<1 && op<1)
    save_result("g51_residual_driven_resolution",(;cases=[record],
        scope="One harmonic axisymmetric annulus, same linear Biot model and Q9/RT1/DGQ1 approximation. Raw broken gradients, fixed norms, no recovery. Complete primary state and q5 raw samples saved; q7 summaries reproducible from that state. No uniform inf-sup, nonlinear, transient, Rayleigh-boundary or production-tunnel qualification."))
    println("RESULT_CASE targets=",record.combined_scoped_targets," interface=",ip," outer=",op);flush(stdout)
    @test run.diagnostics["backward_error"]<1e-9
    @test record.combined_scoped_targets
end
