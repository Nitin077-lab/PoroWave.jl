include("common.jl")
# Independently derived lossless continuum half-space solution in (U,r).
# No incident.jl modes or assembled FE matrices enter this construction.
function rayleigh_reference(m,w)
    rho=(1-m.n)*m.rho_s+m.n*m.rho_f;mr=m.rho_f*m.tau/m.n
    ld=2m.G*m.nu/(1-2m.nu)
    R=[rho m.rho_f;m.rho_f mr]
    H=[ld+2m.G+m.alpha^2/m.invM m.alpha/m.invM;m.alpha/m.invM 1/m.invM]
    eig=eigen(Symmetric(H),Symmetric(R));cp=sqrt.(eig.values);avec=eig.vectors
    cs=sqrt(m.G/(rho-m.rho_f^2/mr));ratio=-m.rho_f/mr
    function modes(c)
        k=w/c;qs=sqrt(k^2-(w/cs)^2)
        U=Vector{ComplexF64}[];r=Vector{ComplexF64}[];pr=ComplexF64[];q=Float64[]
        for j in 1:2
            qp=sqrt(k^2-(w/cp[j])^2);push!(q,qp)
            push!(U,avec[1,j]*[im*k,qp]);push!(r,avec[2,j]*[im*k,qp])
            push!(pr,(w/cp[j])^2*(m.alpha*avec[1,j]+avec[2,j])/m.invM)
        end
        push!(q,qs);push!(U,[-im*qs,-k]);push!(r,ratio*U[end]);push!(pr,0im)
        B=zeros(3,3)
        for j in 1:3
            divu=im*k*U[j][1]+q[j]*U[j][2]
            B[1,j]=real(ld*divu+2m.G*q[j]*U[j][2]-m.alpha*pr[j])
            B[2,j]=imag(m.G*(q[j]*U[j][1]+im*k*U[j][2]))
            B[3,j]=real(m.G*k*r[j][2])
        end
        B./=transpose([norm(B[:,j]) for j in 1:3])
        (;k,q,U,r,pr,B)
    end
    limit=min(cs,minimum(cp));speeds=range(.3limit,.9999limit;length=400)
    brackets=[(a,b) for (a,b) in zip(speeds[1:end-1],speeds[2:end]) if det(modes(a).B)*det(modes(b).B)<0]
    length(brackets)==1 || error("expected one decaying surface root; found $(length(brackets))")
    lo,hi=only(brackets)
    for _ in 1:65
        mid=(lo+hi)/2
        if det(modes(lo).B)*det(modes(mid).B)<=0;hi=mid;else;lo=mid;end
    end
    c=(lo+hi)/2;v=modes(c)
    # Use unscaled physical boundary matrix to recover amplitudes with scaling.
    B=zeros(ComplexF64,3,3)
    for j in 1:3
        divu=im*v.k*v.U[j][1]+v.q[j]*v.U[j][2]
        B[:,j]=[ld*divu+2m.G*v.q[j]*v.U[j][2]-m.alpha*v.pr[j],m.G*(v.q[j]*v.U[j][1]+im*v.k*v.U[j][2]),m.G*v.k*v.r[j][2]]
    end
    scale=[norm(B[:,j]) for j in 1:3];am=svd(B./transpose(scale)).V[:,end]./scale
    am*=1e-6/sum(am[j]*v.U[j][1] for j in 1:3)
    function field(x,y)
        u=zeros(ComplexF64,2);r=zero(u);gu=zeros(ComplexF64,2,2);gr=zero(gu);p=0im
        lapu=zero(u);gradp=zero(u)
        for j in 1:3
            ex=am[j]*exp(im*v.k*x+v.q[j]*y);d=[im*v.k,v.q[j]]
            u+=v.U[j]*ex;r+=v.r[j]*ex;gu+=v.U[j]*transpose(d)*ex;gr+=v.r[j]*transpose(d)*ex
            p+=v.pr[j]*ex;lapu+=(v.q[j]^2-v.k^2)*v.U[j]*ex;gradp+=d*v.pr[j]*ex
        end
        stress=ld*tr(gu)*Matrix{ComplexF64}(I,2,2)+m.G*(gu+transpose(gu))-m.alpha*p*Matrix{ComplexF64}(I,2,2)
        # grad(div u) = -(grad p)/Malpha only when div r relation included;
        # compute explicitly by differentiating each potential.
        gd=zeros(ComplexF64,2)
        for j in 1:3
            gd+=[im*v.k,v.q[j]]*(im*v.k*v.U[j][1]+v.q[j]*v.U[j][2])*am[j]*exp(im*v.k*x+v.q[j]*y)
        end
        solid=(ld+m.G)*gd+m.G*lapu-m.alpha*gradp+w^2*(rho*u+m.rho_f*r)
        fluid=-gradp+w^2*(m.rho_f*u+mr*r)
        (;u,r,gu,p,stress,solid,fluid,storage=m.alpha*tr(gu)+tr(gr)+m.invM*p)
    end
    (;field,c,k=v.k,w,cp,cs,root_residual=norm(B*am)/norm(am)/maximum(scale))
end

function rayleigh_case(nx,ny,steps)
    m=P.production_material(;kD=Inf);w=2pi;ref=rayleigh_reference(m,w);L=2pi/ref.k;depth=L
    mesh=P.rect_mesh(0.,L,-depth,0.,nx,ny);dm=P.conservative_rt1_dofs(mesh);c=P.Constraints();ps=m.G
    left=sort(mesh.sets[:left];by=i->mesh.X[2,i]);right=sort(mesh.sets[:right];by=i->mesh.X[2,i])
    for (l,r) in zip(left,right),j in 1:2;P.mpc!(c,dm.U[j,r],[(dm.U[j,l],1.)]);end
    for iy in 1:ny,j in 1:2
        el=iy;er=(nx-1)*ny+iy;P.mpc!(c,dm.F[2+j,er],[(dm.F[6+j,el],-1.)])
    end
    for o in dm.owners
        length(o)==1 || continue
        e,j=only(o);j==3 || continue
        for d in dm.F[5:6,e];P.fix!(c,d);end # sealed surface; solid traction naturally zero
    end
    T,g=P.conservative_transformation(dm,c);K,C,M=P.conservative_KCM(mesh,dm,[m];ps)
    sys=P.conservative_transient_system(K,C,M,T);b=zeros(dm.n);bv=zero(b);force=zeros(ComplexF64,dm.n)
    storage=zeros(dm.n);storage_v=zero(storage)
    for e in axes(mesh.E,2)
        nd=mesh.E[:,e];X=mesh.X[:,nd];rd=vcat(dm.F[:,e],dm.interior[:,e]);signs=vcat(dm.signs[:,e],ones(4))
        for (xi,eta,wt) in P.gauss2d(5)
            R,_,N,_,dj=P.rt1_values(X,xi,eta);f=ref.field((X*N)...)
            storage[dm.P[:,e]]+=ps*m.invM*real(f.p)*P.shape_q1(xi,eta)*wt*dj
            storage_v[dm.P[:,e]]+=ps*m.invM*real(-im*w*f.p)*P.shape_q1(xi,eta)*wt*dj
            for (dest,uf,rf) in ((b,real.(f.u),real.(f.r)),(bv,real.(-im*w*f.u),real.(-im*w*f.r)))
                tu=P.density(m)*uf+m.rho_f*rf;tr=m.rho_f*uf+m.rho_f*m.tau/m.n*rf
                for a in 1:9,j in 1:2;dest[dm.U[j,nd[a]]]+=tu[j]*N[a]*wt*dj;end
                dest[rd]+=(transpose(R)*tr).*signs*wt*dj
            end
        end
    end
    # Exact natural bottom traction and pore pressure. No absorber is used here.
    gx,gw=P.gauss1d(5)
    for o in dm.owners
        length(o)==1 || continue
        e,j=only(o);j==1 || continue
        nd=mesh.E[:,e];X=mesh.X[:,nd];rd=vcat(dm.F[:,e],dm.interior[:,e]);signs=vcat(dm.signs[:,e],ones(4))
        for (s,wt) in zip(gx,gw)
            R,_,N,dN,_=P.rt1_values(X,s,-1.);t=X*dN[1,:];normal=[t[2],-t[1]];jac=norm(normal);normal/=jac
            f=ref.field((X*N)...);traction=f.stress*normal
            for a in 1:9,j in 1:2;force[dm.U[j,nd[a]]]+=traction[j]*N[a]*wt*jac;end
            force[rd]-=f.p*(transpose(R)*normal).*signs*wt*jac
        end
    end
    # Mixed-compatible projection: minimize mass-norm error while preserving
    # the reference pressure's DG storage moments, for both q and qdot.
    # Unlike unconstrained mass projection this does not create an initial
    # compressional pressure pulse from small cancellation errors in div(U,r).
    nq=length(sys.q);np=length(sys.p)
    projection=lu([sys.M[sys.q,sys.q] transpose(sys.B);sys.B spzeros(np,np)])
    q0=(projection\vcat((transpose(T)*b)[sys.q],(transpose(T)*storage)[sys.p]))[1:nq]
    v0=(projection\vcat((transpose(T)*bv)[sys.q],(transpose(T)*storage_v)[sys.p]))[1:nq]
    dt=1/steps;run=P.integrate_conservative(K,C,M,T;force=t->real.(force*exp(-im*w*t)),dt,nsteps=steps,q0,v0)
    pressure_by_time=Any[]
    errs=zeros(3);den=zeros(3);peak=zeros(3);normpeak=zeros(3);maxcell=0.;times=Float64[];ux=Float64[];uy=Float64[];uxe=Float64[];uye=Float64[]
    for it in unique(round.(Int,range(1,steps+1;length=17)))
        t=run.times[it];ep0=errs[3];rp0=den[3]
        for e in axes(mesh.E,2),(xi,eta,wt) in P.gauss2d(3)
            f=P.conservative_fields(mesh,dm,run.X[it,:],e,xi,eta;ps);r=ref.field(f.position...)
            exact=real.([r.u[1],r.u[2],r.p]*exp(-im*w*t));raw=real.([f.U[1],f.U[2],f.p])
            errs+=(raw-exact).^2*wt*f.detJ;den+=exact.^2*wt*f.detJ;peak=max.(peak,abs.(raw-exact));normpeak=max.(normpeak,abs.(exact))
        end
        push!(pressure_by_time,(;t,p_L2=sqrt((errs[3]-ep0)/(den[3]-rp0))))
        a=P.conservative_instantaneous_budget(mesh,dm,run.X[it,:],run.V[it,:],[m];ps,nq=3);maxcell=max(maxcell,maximum(abs,a.defect))
    end
    node=mesh.sets[:top][1];for (it,t) in enumerate(run.times)
        r=ref.field(mesh.X[:,node]...);push!(times,t);push!(ux,run.X[it,dm.U[1,node]]);push!(uy,run.X[it,dm.U[2,node]])
        push!(uxe,real(r.u[1]*exp(-im*w*t)));push!(uye,real(r.u[2]*exp(-im*w*t)))
    end
    surf=ref.field(0.,0.);scale=m.G*ref.k*1e-6
    @test norm(surf.stress[:,2])/scale<1e-8
    @test abs(surf.r[2])/1e-6<1e-8
    r=ref.field(.17L,-.13L)
    @test norm(r.solid)/(m.G*ref.k^2*1e-6)<1e-8
    @test norm(r.fluid)/(m.G*ref.k^2*1e-6)<1e-8
    @test abs(r.storage)/(ref.k*1e-6)<1e-9
    row=(;nx,ny,steps,dt,speed=ref.c,wavelength=L,root_residual=ref.root_residual,
        Ux_L2=sqrt(errs[1]/den[1]),Uy_L2=sqrt(errs[2]/den[2]),p_L2=sqrt(errs[3]/den[3]),p_peak=peak[3]/normpeak[3],
        pressure_by_time,max_cell_defect=maxcell,surface_Ux_L2=norm(ux-uxe)/norm(uxe),surface_Uy_L2=norm(uy-uye)/norm(uye))
    save_result("g36_rayleigh_trace_$(nx)",(;times,ux,uy,uxe,uye));println(row);flush(stdout);row
end
records=Any[]
@testset "G36 transient conservative Rayleigh wave, sealed lossless surface" begin
    for (nx,ny,steps) in ((8,8,80),(16,16,160),(32,32,320))
        row=rayleigh_case(nx,ny,steps);push!(records,row)
        save_result("g36_conservative_rayleigh",Dict("cases"=>records,"scope"=>"Lossless Biot sealed-surface Rayleigh wave, periodic sides and exact time-dependent bottom natural loading. Independent continuum modes/root. Not a viscous Rayleigh pulse or absorbing boundary qualification."))
        @test row.max_cell_defect<1e-12
    end
    @test records[end].p_L2<.02
    @test records[end].Ux_L2<.01
    @test records[end].Uy_L2<.01
    @test records[end].p_L2<records[1].p_L2/8
end
