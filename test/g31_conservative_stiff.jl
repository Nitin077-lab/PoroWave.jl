include("common.jl")
include("conservative_transient_runs.jl")
rows=Any[]
@testset "G31 stiff transient and explicit numerical dissipation" begin
    for invM in (.2,0.)
        f=transient_fixture(;invM);load=zeros(size(f.K,1));load[f.dm.U[1,f.mesh.sets[:right]]].=.01
        errors=Any[]
        for dt in (.01,.005,.0025,.00125)
            ns=round(Int,1/dt)
            h=P.integrate_conservative_sdirk(f.K,f.C,f.M,f.T;force=t->load*cos(1.1t),dt,nsteps=ns)
            ref=transient_reference(f,load,1.1,dt,ns);ud=vec(f.dm.U);pd=vec(f.dm.P)
            eu=norm(h.X[:,ud]-ref.X[:,ud])/norm(ref.X[:,ud]);ep=norm(h.X[:,pd]-ref.X[:,pd])/norm(ref.X[:,pd])
            maxcell=0.;energies=Float64[]
            for j in 1:ns+1
                b=P.conservative_instantaneous_budget(f.mesh,f.dm,h.X[j,:],h.V[j,:],[f.m];ps=2.)
                maxcell=max(maxcell,maximum(abs,b.defect));push!(energies,b.stored+b.kinetic)
            end
            balance=maximum(abs.(energies.-energies[1].-vcat(0.,cumsum(h.work-h.stage_darcy-h.numerical_loss))))/maximum(energies)
            @test maxcell<1e-13
            @test balance<1e-9
            @test minimum(h.stage_darcy)>=0
            push!(errors,(;dt,U=eu,p=ep,max_cell_defect=maxcell,energy_accounting_relative=balance,
              Darcy=sum(h.stage_darcy),signed_numerical_loss=sum(h.numerical_loss)))
            println("SDIRK invM=",invM," ",last(errors));flush(stdout)
        end
        @test errors[end].U<errors[1].U/30
        @test errors[end].p<errors[1].p/30
        @test errors[end].p<.005
        push!(rows,(;case="forced FE",invM,errors))
    end
    # A decoupled solenoidal fluid relaxation mode has M vdot + C v=0.
    # Scalar invariant subsystem reference exposes stiff ringing and the
    # meaning of numerical loss without pretending that it is a tunnel run.
    M=sparse(reshape([1.],1,1));C=sparse(reshape([1e6],1,1));K=spzeros(1,1);T=sparse(reshape([1.],1,1))
    dt=1e-4;ns=10;v0=[1.];q0=[0.]
    aa=P.integrate_conservative(K,C,M,T;dt,nsteps=ns,q0,v0)
    sd=P.integrate_conservative_sdirk(K,C,M,T;dt,nsteps=ns,q0,v0)
    exactv=exp.(-1e6*sd.times);exactq=(1 .- exactv)/1e6
    @test aa.V[2,1]<-.9
    @test abs(sd.V[end,1])<1e-10
    @test abs(sd.X[end,1]-exactq[end])<1e-15
    @test abs(.5sd.V[end,1]^2-.5+sum(sd.stage_darcy)+sum(sd.numerical_loss))<1e-12
    push!(rows,(;case="stiff scalar invariant mode",dt,relaxation_time=1e-6,
        average_acceleration_final_velocity=aa.V[end,1],sdirk_final_velocity=sd.V[end,1],exact_final_velocity=exactv[end],
        sdirk_stage_Darcy=sum(sd.stage_darcy),sdirk_numerical_loss=sum(sd.numerical_loss),exact_continuous_Darcy=.5))
end
save_result("g31_conservative_stiff",Dict("cases"=>rows,"scope"=>"L-stable SDIRK2 option; actual FE time convergence plus scalar stiff invariant mode. Numerical dissipation explicitly separate; large-step physical Darcy quadrature is not assumed accurate."))
