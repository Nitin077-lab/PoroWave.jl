include(joinpath(@__DIR__,"common.jl"))
# Independent continuous-time reference: eliminate finite-M pressure by Schur
# complement, or project the incompressible constraint with an SVD nullspace.
# Integrate the resulting ODE by a dense matrix exponential, including sin/cos
# forcing states. The production HHT path retains the full pressure DAE.
rows=[]
@testset "G21 mixed pressure DAE versus continuous semidiscrete exponential" begin
    for invM in (0.,0.5), alpha in (0.,-0.05)
        mesh=rect_mesh(0.,1.,0.,1.,2,1)
        m=Biot(G=1.,nu=.3,n=.3,rho_s=2.,rho_f=1.,alpha=.8,invM=invM,kD=.1,g=1.,tau=1.5)
        dm=P.build_dofs(mesh,[m]); K,C,M=P.assemble_KCM(mesh,dm,[m])
        c=P.Constraints()
        for k in mesh.sets[:left]; P.fixnode!(c,dm,k); end
        T,g=P.transformation(dm,c)
        Kr=Matrix(transpose(T)*K*T); Cr=Matrix(transpose(T)*C*T); Mr=Matrix(transpose(T)*M*T)
        iq=findall(diag(Mr).>0); ip=findall(diag(Mr).==0)
        B=Kr[ip,iq]; Kq=Kr[iq,iq]; Mq=Mr[iq,iq]; Cq=Cr[iq,iq]
        f=zeros(dm.n)
        for k in mesh.sets[:right]; f[dm.U[1,k]]=.01; end
        fr=transpose(T)*f; fq=fr[iq]; w=1.1
        if invM>0
            pressure_map=-(Kr[ip,ip]\B)
            Z=Matrix{Float64}(I,length(iq),length(iq)); Ks=Kq+B'*pressure_map
        else
            @test rank(B)==length(ip)
            Z=nullspace(B); Ks=Z'*Kq*Z
        end
        Ms=Z'*Mq*Z; Cs=Z'*Cq*Z; fs=Z'*fq; nd=size(Z,2)
        L=zeros(2nd+2,2nd+2)
        L[1:nd,nd+1:2nd]=Matrix{Float64}(I,nd,nd)
        L[nd+1:2nd,1:nd]=-(Ms\Ks); L[nd+1:2nd,nd+1:2nd]=-(Ms\Cs)
        L[nd+1:2nd,2nd+1]=Ms\fs
        L[2nd+1,2nd+2]=w; L[2nd+2,2nd+1]=-w
        function reference(dt,steps)
            E=exp(dt*L); state=zeros(2nd+2); state[end]=1
            R=zeros(steps+1,dm.n)
            for j in 1:steps
                state=E*state; q=Z*state[1:nd]; v=Z*state[nd+1:2nd]
                if invM>0
                    p=pressure_map*q
                else
                    rhs=fq*state[2nd+1]-Cq*v-Kq*q
                    p=(B*(Mq\B'))\(B*(Mq\rhs))
                end
                raw=zeros(size(T,2)); raw[iq]=q; raw[ip]=p; R[j+1,:]=T*raw
            end
            R
        end
        errors=[]
        for dt in (.02,.01,.005)
            ns=round(Int,2/dt); ref=reference(dt,ns)
            times,H=P.integrate_hht(K,C,M,T,im.*f,zero(f),zero(f);omega=w,dt=dt,nsteps=ns,Tr=0.,alpha=alpha,record=collect(1:dm.n))
            ud=vec(dm.U); pd=filter(>(0),dm.P)
            eu=norm(H[:,ud]-ref[:,ud])/norm(ref[:,ud]); ep=norm(H[:,pd]-ref[:,pd])/norm(ref[:,pd])
            push!(errors,(;dt,U=eu,p=ep))
        end
        ratesU=[log2(errors[i].U/errors[i+1].U) for i in 1:2]
        ratesP=[log2(errors[i].p/errors[i+1].p) for i in 1:2]
        @test minimum(ratesU)>1.8 && minimum(ratesP)>1.8
        @test errors[end].U<.001 && errors[end].p<.001
        push!(rows,(;invM,alpha,errors,ratesU,ratesP))
    end
end
save_result("g21_mixed_transient",Dict("cases"=>rows,"scope"=>"continuous semidiscrete reference; no spatial continuum or PML claim"))
