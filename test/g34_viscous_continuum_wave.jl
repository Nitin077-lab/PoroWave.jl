include("common.jl")
records=Any[]
# Reference obtained from the continuum Fourier symbol at physical wavenumber k.
# No assembled FE matrices enter the reference frequency, decay or polarization.
function viscous_wave(nx,kD,stepsperperiod)
    m=P.production_material(;kD);L=80.;k=2pi/L
    R=[P.density(m) m.rho_f;m.rho_f m.rho_f*m.tau/m.n]
    @test isposdef(Symmetric(R))
    H=[P.lame(m)+2m.G+m.alpha^2/m.invM m.alpha/m.invM;m.alpha/m.invM 1/m.invM]
    D=[0. 0.;0. m.rho_f*m.g/m.kD]
    Q=[zeros(2,2) Matrix{Float64}(I,2,2);-k^2*(R\H) -(R\D)]
    ev=eigen(Q);idx=argmax(imag.(ev.values));lam=ev.values[idx]
    imag(lam)>0 || error("no propagating branch")
    a=ev.vectors[1:2,idx];a*=1e-6/a[1]
    @test norm((lam^2*R+lam*D+k^2*H)*a)/(norm(k^2*H)*norm(a))<1e-8
    mesh=P.rect_mesh(0.,L,0.,1.,nx,1);dm=P.conservative_rt1_dofs(mesh);c=P.Constraints()
    for node in axes(mesh.X,2);P.fix!(c,dm.U[2,node]);end
    for o in dm.owners
        length(o)==1 || continue
        e,j=only(o);j in (1,3) || continue
        for d in dm.F[2j-1:2j,e];P.fix!(c,d);end
    end
    # Periodic transverse planes have no absorbing treatment and no endwall.
    left=sort(mesh.sets[:left];by=i->mesh.X[2,i]);right=sort(mesh.sets[:right];by=i->mesh.X[2,i])
    for (l,r) in zip(left,right);P.mpc!(c,dm.U[1,r],[(dm.U[1,l],1.)]);end
    # Outward reference normals oppose each other; physical relative flow agrees.
    for j in 1:2;P.mpc!(c,dm.F[2+j,nx],[(dm.F[6+j,1],-1.)]);end
    T,g=P.conservative_transformation(dm,c);ps=m.G
    K,C,M=P.conservative_KCM(mesh,dm,[m];ps);sys=P.conservative_transient_system(K,C,M,T)
    b=zeros(dm.n);bv=zero(b)
    for e in axes(mesh.E,2)
        nd=mesh.E[:,e];X=mesh.X[:,nd];rd=vcat(dm.F[:,e],dm.interior[:,e]);signs=vcat(dm.signs[:,e],ones(4))
        for (xi,eta,w) in P.gauss2d(5)
            Rf,_,N,_,dj=P.rt1_values(X,xi,eta);x=(X*N)[1]
            for (dest,q) in ((b,real.(a*exp(im*k*x))),(bv,real.(lam*a*exp(im*k*x))))
                target=R*q
                for j in 1:9;dest[dm.U[1,nd[j]]]+=target[1]*N[j]*w*dj;end
                dest[rd]+=(Rf[1,:].*signs)*target[2]*w*dj
            end
        end
    end
    q0=sys.M[sys.q,sys.q]\(transpose(T)*b)[sys.q];v0=sys.M[sys.q,sys.q]\(transpose(T)*bv)[sys.q]
    period=2pi/imag(lam);dt=period/stepsperperiod;ns=2stepsperperiod
    run=P.integrate_conservative_sdirk(K,C,M,T;dt,nsteps=ns,q0,v0)
    errors=zeros(3);refs=zeros(3);peaks=zeros(3);refpeaks=zeros(3);maxcell=0.;Es=Float64[];ts=Float64[]
    pressure=-im*k*(m.alpha*a[1]+a[2])/m.invM
    # Spatial-volume and sampled-time errors, no recovered/smoothed pressure.
    frames=unique(round.(Int,range(1,ns+1;length=41)))
    for j in frames
        t=run.times[j];push!(ts,t)
        for e in axes(mesh.E,2),(xi,eta,w) in P.gauss2d(4)
            f=P.conservative_fields(mesh,dm,run.X[j,:],e,xi,eta;ps)
            ref=real.([a[1],a[2],pressure]*exp(lam*t+im*k*f.position[1]));computed=real.([f.U[1],f.r[1],f.p]);wt=w*f.detJ
            errors+=(computed-ref).^2*wt;refs+=ref.^2*wt;peaks=max.(peaks,abs.(computed-ref));refpeaks=max.(refpeaks,abs.(ref))
        end
        budget=P.conservative_instantaneous_budget(mesh,dm,run.X[j,:],run.V[j,:],[m];ps)
        maxcell=max(maxcell,maximum(abs,budget.defect));push!(Es,budget.stored+budget.kinetic)
    end
    # Exact spatially integrated real Fourier-mode energy and physical Darcy.
    E0=L/4*(real(dot(a,k^2*H*a))+abs2(lam)*real(dot(a,R*a)))
    rate0=L/2*abs2(lam)*real(dot(a,D*a));tf=last(run.times)
    exactD=real(lam)==0 ? rate0*tf : rate0*expm1(2real(lam)*tf)/(2real(lam))
    exactE=E0*exp.(2real(lam)*ts)
    energy_error=maximum(abs.(Es-exactE))/E0
    darcy_error=abs(sum(run.stage_darcy)-exactD)/E0
    identity=abs(last(Es)-first(Es)+sum(run.stage_darcy)+sum(run.numerical_loss))/E0
    row=(;nx,kD,stepsperperiod,dt,frequency=imag(lam)/2pi,temporal_decay_rate=-real(lam),phase_speed=imag(lam)/k,
      U_L2=sqrt(errors[1]/refs[1]),r_L2=sqrt(errors[2]/refs[2]),p_L2=sqrt(errors[3]/refs[3]),
      U_peak=peaks[1]/refpeaks[1],p_peak=peaks[3]/refpeaks[3],max_cell_defect=maxcell,
      energy_error_E0=energy_error,Darcy_error_E0=darcy_error,exact_Darcy=exactD,numerical_Darcy=sum(run.stage_darcy),
      signed_integration_residual=sum(run.numerical_loss),energy_identity=identity)
    println(row);flush(stdout);row
end
@testset "G34 viscous production-soil continuum travelling mode" begin
    for kd in (1e-5,1e-3)
        for (nx,nt) in ((16,160),(32,320),(64,640),(32,640))
            r=viscous_wave(nx,kd,nt);push!(records,r)
            save_result("g34_viscous_continuum_wave",Dict("cases"=>records,"scope"=>"Transient attenuating fast longitudinal continuum Fourier mode, periodic 80m soil domain. No absorbing boundary or Rayleigh test. Pressure errors are volume/sampled-time norms; energy errors use fixed exact E0."))
            @test r.energy_identity<1e-6
            @test r.max_cell_defect<1e-10
            if nx==64
                @test r.U_L2<.002
                @test r.p_L2<.002
                @test r.energy_error_E0<.002
                @test r.Darcy_error_E0<.002
            end
        end
        rows=filter(x->x.kD==kd,records)
        @test rows[3].p_L2<rows[1].p_L2/8
        @test rows[3].U_L2<rows[1].U_L2/8
    end
end
