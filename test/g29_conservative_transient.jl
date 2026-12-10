include("common.jl")
include("conservative_transient_runs.jl")
rows=Any[]
@testset "G29 conservative transient versus exact semidiscrete evolution" begin
    for invM in (.2,0.)
        f=transient_fixture(;invM);load=zeros(size(f.K,1));load[f.dm.U[1,f.mesh.sets[:right]]].=.01
        omega=1.1;errors=Any[]
        for dt in (.02,.01,.005,.0025)
            ns=round(Int,1/dt)
            run=P.integrate_conservative(f.K,f.C,f.M,f.T;force=t->load*cos(omega*t),dt,nsteps=ns)
            ref=transient_reference(f,load,omega,dt,ns)
            ud=vec(f.dm.U);pd=vec(f.dm.P)
            eu=norm(run.X[:,ud]-ref.X[:,ud])/norm(ref.X[:,ud])
            ep=norm(run.X[:,pd]-ref.X[:,pd])/norm(ref.X[:,pd])
            ev=norm(run.V[:,ud]-ref.V[:,ud])/norm(ref.V[:,ud])
            maxcell=jump=0.;energies=Float64[];rate_error=0.
            for j in 1:ns+1
                b=P.conservative_instantaneous_budget(f.mesh,f.dm,run.X[j,:],run.V[j,:],[f.m];ps=2.)
                maxcell=max(maxcell,maximum(abs,b.defect));jump=max(jump,b.face_jump)
                push!(energies,b.stored+b.kinetic)
                matrix_rate=dot(run.V[j,:],f.C*run.V[j,:])
                rate_error=max(rate_error,abs(b.darcy_rate-matrix_rate))
            end
            cumulative=vcat(0.,cumsum(run.work-run.midpoint_darcy))
            eb=maximum(abs.(energies.-energies[1].-cumulative))/maximum(energies)
            @test maxcell<1e-13
            @test jump<1e-15
            @test eb<1e-8
            @test rate_error<1e-12
            push!(errors,(;dt,U=eu,p=ep,V=ev,max_cell_defect=maxcell,max_face_jump=jump,energy_balance_relative=eb))
            println("invM=",invM," ",last(errors));flush(stdout)
        end
        ratesU=[log2(errors[j].U/errors[j+1].U) for j in 1:length(errors)-1]
        ratesP=[log2(errors[j].p/errors[j+1].p) for j in 1:length(errors)-1]
        @test minimum(ratesU)>1.8
        @test minimum(ratesP)>1.8
        @test errors[end].U<.002
        @test errors[end].p<.005
        push!(rows,(;invM,errors,ratesU,ratesP))
    end
end
save_result("g29_conservative_transient",Dict("cases"=>rows,"scope"=>"Independent continuous semidiscrete matrix exponential. Shared FE matrices; no spatial continuum/tunnel claim. Instantaneous physical energy independently integrated; Darcy work uses midpoint time quadrature."))
