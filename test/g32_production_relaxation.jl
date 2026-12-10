include("common.jl")
include("conservative_transient_runs.jl")
rows=Any[]
@testset "G32 production-material fast hydraulic relaxation" begin
    for kd in (1e-5,1e-7)
        # Physical soil parameters, fixed 1 m mesh. Select a real fast decay
        # eigenmode of the continuous semidiscrete dynamics, not a fitted curve.
        f0=transient_fixture();m=P.production_material(;kD=kd)
        K,C,M=P.conservative_KCM(f0.mesh,f0.dm,[m];ps=m.G)
        s=P.conservative_transient_system(K,C,M,f0.T);iq=s.q;ip=s.p
        B=Matrix(s.B);Pmap=Matrix(s.S)\B
        Mr=Matrix(s.M[iq,iq]);Cr=Matrix(s.C[iq,iq]);Kr=Matrix(s.K[iq,iq])+transpose(B)*Pmap
        nq=length(iq);L=[zeros(nq,nq) Matrix{Float64}(I,nq,nq);-(Mr\Kr) -(Mr\Cr)]
        ev=eigen(L);candidates=findall(z->real(z)<-1 && abs(imag(z))<1e-8*abs(real(z)),ev.values)
        @test !isempty(candidates)
        index=candidates[argmin(real.(ev.values[candidates]))];lambda=real(ev.values[index]);mode=real.(ev.vectors[:,index])
        mode*=1e-5/maximum(abs,mode[nq+1:end]);q0=mode[1:nq];v0=mode[nq+1:end]
        eigres=norm(L*mode-lambda*mode)/(norm(L)*norm(mode))
        @test eigres<1e-12
        tau=-1/lambda
        x0=zeros(size(s.K,1));vel0=zero(x0);x0[iq]=q0;x0[ip]=Pmap*q0;vel0[iq]=v0
        xraw=s.T*x0;vraw=s.T*vel0
        b0=P.conservative_instantaneous_budget(f0.mesh,f0.dm,xraw,vraw,[m];ps=m.G)
        E0=b0.stored+b0.kinetic
        @test abs(b0.darcy_rate+2lambda*E0)/(2abs(lambda)*E0)<1e-6
        for method in (:average_acceleration,:sdirk2)
            errors=Any[]
            for subdivisions in (4,8,16)
                dt=tau/subdivisions;ns=5subdivisions
                integrate=method==:sdirk2 ? P.integrate_conservative_sdirk : P.integrate_conservative
                h=integrate(K,C,M,f0.T;dt,nsteps=ns,q0,v0)
                refX=exp.(lambda*h.times)*transpose(xraw);refV=exp.(lambda*h.times)*transpose(vraw)
                vp=norm(h.V-refV)/norm(refV);pp=norm(h.X[:,vec(f0.dm.P)]-refX[:,vec(f0.dm.P)])/norm(refX[:,vec(f0.dm.P)])
                energy=Float64[];maxcell=0.
                for j in 1:ns+1
                    b=P.conservative_instantaneous_budget(f0.mesh,f0.dm,h.X[j,:],h.V[j,:],[m];ps=m.G)
                    push!(energy,b.stored+b.kinetic);maxcell=max(maxcell,maximum(abs,b.defect))
                end
                eerr=maximum(abs.(energy-E0*exp.(2lambda*h.times)))/E0
                loss=method==:sdirk2 ? sum(h.stage_darcy) : sum(h.midpoint_darcy)
                loss_error=abs(loss-E0*(1-exp(-10)))/E0
                @test maxcell<1e-18
                push!(errors,(;dt,V_relative=vp,p_relative=pp,energy_error_normalized_E0=eerr,
                    Darcy_error_normalized_E0=loss_error,max_cell_defect=maxcell,
                    signed_numerical_loss=method==:sdirk2 ? sum(h.numerical_loss) : 0.))
                println("production kD=",kd," ",method," ",last(errors));flush(stdout)
            end
            @test errors[end].V_relative<errors[1].V_relative/12
            @test errors[end].p_relative<errors[1].p_relative/12
            @test errors[end].energy_error_normalized_E0<errors[1].energy_error_normalized_E0/12
            @test errors[end].V_relative<.001
            push!(rows,(;kD=kd,method,decay_rate=lambda,relaxation_time=tau,eigen_residual=eigres,initial_energy=E0,errors))
        end
    end
end
save_result("g32_production_relaxation",Dict("cases"=>rows,"scope"=>"Physical production soil and lower conductivity; exact decay eigenmode of same semidiscrete matrices. Fixed mesh, no continuum spatial/tunnel claim. Darcy and numerical loss kept separate."))
