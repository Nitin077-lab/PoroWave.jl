include("common.jl")
include("conservative_transient_runs.jl")
rows=Any[]
@testset "G30 unforced conservative physical energy" begin
    for invM in (.2,0.),kd in (Inf,.1)
        f=transient_fixture(;invM,kD=kd);zero_load=zeros(size(f.K,1))
        basis=transient_reference(f,zero_load,1.,.01,1)
        eig=eigen(Symmetric(basis.Ks),Symmetric(basis.Ms))
        index=findfirst(>(1e-7*maximum(abs,eig.values)),eig.values)
        @test index!==nothing
        q0=basis.Z*eig.vectors[:,index]*1e-3;v0=zero(q0)
        errors=Any[]
        for dt in (.02,.01,.005)
            ns=round(Int,1/dt)
            h=P.integrate_conservative(f.K,f.C,f.M,f.T;dt,nsteps=ns,q0,v0)
            r=transient_reference(f,zero_load,1.,dt,ns;q0,v0)
            energy=Float64[];exact=Float64[];maxcell=0.
            for j in 1:ns+1
                b=P.conservative_instantaneous_budget(f.mesh,f.dm,h.X[j,:],h.V[j,:],[f.m];ps=2.)
                br=P.conservative_instantaneous_budget(f.mesh,f.dm,r.X[j,:],r.V[j,:],[f.m];ps=2.)
                push!(energy,b.stored+b.kinetic);push!(exact,br.stored+br.kinetic)
                maxcell=max(maxcell,maximum(abs,b.defect))
            end
            E0=first(exact);residual=maximum(abs.(energy.-energy[1].+vcat(0.,cumsum(h.midpoint_darcy))))/E0
            time_error=maximum(abs.(energy-exact))/E0
            @test maxcell<1e-13
            @test residual<1e-8
            @test minimum(h.midpoint_darcy)>=-1e-22
            @test maximum(diff(energy))<E0*1e-9
            if isinf(kd)
                @test maximum(abs.(energy.-energy[1]))/E0<1e-8
                @test sum(h.midpoint_darcy)==0
            end
            err=(;dt,energy_identity_relative=residual,energy_time_error_relative=time_error,
                loss_discrete=sum(h.midpoint_darcy),loss_continuous_reference=exact[1]-exact[end],initial_energy=E0,max_cell_defect=maxcell)
            push!(errors,err);println("free invM=",invM," kD=",kd," ",err);flush(stdout)
        end
        if isfinite(kd)
            rates=[log2(errors[j].energy_time_error_relative/errors[j+1].energy_time_error_relative) for j in 1:2]
            @test minimum(rates)>1.8
        end
        push!(rows,(;invM,kD=kd,errors))
    end
end
save_result("g30_conservative_energy",Dict("cases"=>rows,"scope"=>"Nonzero compatible initial state, inviscid limit and physical Darcy decay. Exact continuous semidiscrete evolution is distinct from midpoint discrete Darcy work. No artificial damping used."))
