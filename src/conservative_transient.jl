# Full mixed conservative transient branch. Pressure remains algebraic.
# Homogeneous stationary essential constraints; zero fluid source only.
# Newmark average acceleration, without HHT/artificial damping.

"Independent real K,C,M assembly for the conservative RT0/RT1 spaces."
function conservative_KCM(mesh,dm,mats;ps=1.,nq=4)
    all(relative_inertia,mats) || throw(ArgumentError("up is supported only by the mixed frequency-domain solver"))
    ps>0 && isfinite(ps) && nq>=3 || throw(ArgumentError("invalid scale/quadrature"))
    high=dm isa ConservativeRT1Dofs
    high || dm isa ConservativeDofs || throw(ArgumentError("conservative DOFs required"))
    ii=Int[];jj=Int[];kv=Float64[];cv=Float64[];mv=Float64[]
    for e in axes(mesh.E,2)
        m=mats[mesh.mat[e]]
        m isa Biot && isfinite(m.invM) && m.invM>=0 || error("finite/incompressible Biot soil required")
        require_constant_drag(m, "The conservative transient element")
        m.kD>0 && 0<m.n<1 && m.G>0 && -1<m.nu<.5 && m.rho_s>0 && m.rho_f>0 || error("invalid material")
        nodes=mesh.E[:,e];X=mesh.X[:,nodes]
        nr=high ? 12 : 4;np=high ? 4 : 1;nt=18+nr+np;ir=19:18+nr;ip=19+nr:nt
        signs=high ? vcat(dm.signs[:,e],ones(4)) : dm.signs[:,e]
        K=zeros(nt,nt);C=zeros(nt,nt);M=zeros(nt,nt)
        for (xi,eta,w) in gauss2d(nq)
            R,divR,N,dN,dj=high ? rt1_values(X,xi,eta) : rt0_values(X,xi,eta)
            R=R*Diagonal(signs);divR=divR.*signs;Np=high ? shape_q1(xi,eta) : [1.]
            _,dx=jacobian(X,dN);wt=w*dj;Nu=zeros(2,18);strain=zeros(3,18);du=zeros(18)
            for a in 1:9
                Nu[1,2a-1]=N[a];Nu[2,2a]=N[a]
                strain[1,2a-1]=dx[1,a];strain[2,2a]=dx[2,a]
                strain[3,2a-1]=dx[2,a];strain[3,2a]=dx[1,a]
                du[2a-1]=dx[1,a];du[2a]=dx[2,a]
            end
            lam=lame(m);D=[lam+2m.G lam 0.;lam lam+2m.G 0.;0. 0. m.G]
            K[1:18,1:18]+=transpose(strain)*D*strain*wt
            ur=-ps*m.alpha*du*transpose(Np)*wt;rp=-ps*divR*transpose(Np)*wt
            K[1:18,ip]+=ur;K[ip,1:18]+=transpose(ur)
            K[ir,ip]+=rp;K[ip,ir]+=transpose(rp)
            K[ip,ip]-=ps^2*m.invM*Np*transpose(Np)*wt
            M[1:18,1:18]+=density(m)*transpose(Nu)*Nu*wt
            cross=m.rho_f*transpose(Nu)*R*wt
            M[1:18,ir]+=cross;M[ir,1:18]+=transpose(cross)
            M[ir,ir]+=m.tau*m.rho_f/m.n*transpose(R)*R*wt
            C[ir,ir]+=m.rho_f*m.g/m.kD*transpose(R)*R*wt
        end
        ds=high ? vcat(vec(dm.U[:,nodes]),dm.F[:,e],dm.interior[:,e],dm.P[:,e]) : vcat(vec(dm.U[:,nodes]),dm.F[:,e],dm.P[e])
        for b in 1:nt,a in 1:nt
            push!(ii,ds[a]);push!(jj,ds[b]);push!(kv,K[a,b]);push!(cv,C[a,b]);push!(mv,M[a,b])
        end
    end
    sparse(ii,jj,kv,dm.n,dm.n),sparse(ii,jj,cv,dm.n,dm.n),sparse(ii,jj,mv,dm.n,dm.n)
end

function conservative_real(A)
    entries=A isa SparseMatrixCSC ? nonzeros(A) : A
    all(isfinite,entries) || throw(ArgumentError("nonfinite transient input"))
    all(iszero,imag.(entries)) || throw(ArgumentError("real transient data required"))
    real.(A)
end

"Reduce with stationary homogeneous T. q indexes mechanical coordinates, p algebraic pressure."
function conservative_transient_system(K,C,M,T)
    T=sparse(conservative_real(T));Kt=sparse(transpose(T)*conservative_real(K)*T)
    Ct=sparse(transpose(T)*conservative_real(C)*T);Mt=sparse(transpose(T)*conservative_real(M)*T)
    q=findall(>(0),diag(Mt));p=findall(iszero,diag(Mt))
    length(q)+length(p)==size(Mt,1) || error("invalid mass diagonal")
    isempty(q) && error("no dynamic coordinates")
    iszero(norm(Mt[p,:])) && iszero(norm(Ct[p,:])) || error("pressure mixed with mechanical coordinates")
    B=Kt[p,q];S=-Kt[p,p]
    finite=findall(>(0),diag(S));zero=findall(iszero,diag(S))
    length(finite)+length(zero)==length(p) || error("invalid pressure storage")
    iszero(norm(S[zero,:])) || error("unsupported coupled singular pressure storage")
    # A pressure gauge / dependent incompressible constraint must be resolved
    # explicitly by the caller, never hidden with a diagonal penalty.
    (;T,K=Kt,C=Ct,M=Mt,q,p,B,S,finite,zero)
end

"Compute consistent algebraic pressure and acceleration; reject incompatible q0/v0."
function conservative_initial(sys,q0,v0,f0)
    q=conservative_real(q0);v=conservative_real(v0);f=conservative_real(f0)
    length(q)==length(v)==length(sys.q) || throw(DimensionMismatch("initial mechanical coordinates"))
    length(f)==size(sys.K,1) || throw(DimensionMismatch("initial reduced force"))
    all(iszero,f[sys.p]) || error("fluid sources require an explicit source-aware DAE formulation")
    Bz=sys.B[sys.zero,:]
    for (name,z) in (isempty(sys.zero) ? () : (("displacement",q),("velocity",v)))
        tol=1e-10*max(opnorm(Bz,Inf)*norm(z,Inf),1e-30)
        norm(Bz*z,Inf)<=tol || throw(ArgumentError("incompatible incompressible initial $name"))
    end
    pressure=zeros(length(sys.p))
    if !isempty(sys.finite)
        pressure[sys.finite]=sys.S[sys.finite,sys.finite]\(sys.B[sys.finite,:]*q)
    end
    Mq=sys.M[sys.q,sys.q];rhs=f[sys.q]-sys.C[sys.q,sys.q]*v-sys.K[sys.q,sys.q]*q-transpose(sys.B)*pressure
    if isempty(sys.zero)
        a=Mq\rhs
    else
        Z=spzeros(length(sys.zero),length(sys.zero))
        saddle=[Mq transpose(Bz); Bz Z]
        sol=saddle\vcat(rhs,zeros(length(sys.zero)))
        a=sol[1:length(q)];pressure[sys.zero]=sol[length(q)+1:end]
    end
    x=zeros(size(sys.K,1));x[sys.q]=q;x[sys.p]=pressure
    (;x,v,a)
end

"""
Average-acceleration mixed DAE integration with algebraic endpoint pressure.
force(t) is a REAL raw generalized mechanical load; pressure rows must be zero.
q0/v0 refer to reduced mechanical coordinates. T represents stationary ZERO
essential values only. Nonzero moving-boundary lifts and sources are not handled.
Return raw x, mechanical velocity/acceleration (pressure entries zero), and
step work / midpoint physical Darcy loss. The latter is time-discrete quadrature,
not the exact continuous-time dissipation integral. This method is A-stable,
not L-stable: stiff hydraulic relaxation still requires accuracy-resolved dt.
"""
function integrate_conservative(K,C,M,T;force=t->zeros(size(K,1)),dt,nsteps,q0=nothing,v0=nothing)
    isfinite(dt) && dt>0 && nsteps>=1 || throw(ArgumentError("invalid time grid"))
    sys=conservative_transient_system(K,C,M,T);n=size(sys.K,1);nq=length(sys.q)
    q0===nothing && (q0=zeros(nq));v0===nothing && (v0=zeros(nq))
    function load(t)
        raw=conservative_real(force(t));length(raw)==size(K,1) || throw(DimensionMismatch("raw force"))
        reduced_load=transpose(sys.T)*raw
        all(iszero,reduced_load[sys.p]) || error("nonzero pressure/source load unsupported")
        reduced_load
    end
    f=load(0.);initial=conservative_initial(sys,q0,v0,f)
    x=initial.x;v=initial.v;a=initial.a
    E=sparse(sys.K+2/dt*sys.C+4/dt^2*sys.M);factor=lu(E)
    nr=size(K,1);X=zeros(nsteps+1,nr);V=similar(X);A=similar(X)
    work=zeros(nsteps);loss=zeros(nsteps)
    function record!(j,x,v,a)
        vr=zeros(n);ar=zeros(n);vr[sys.q]=v;ar[sys.q]=a
        X[j,:]=sys.T*x;V[j,:]=sys.T*vr;A[j,:]=sys.T*ar
    end
    record!(1,x,v,a)
    for step in 1:nsteps
        f1=load(step*dt);q=x[sys.q];qp=q+dt*v+dt^2*a/4;vp=v+dt*a/2
        pred=zeros(n);vel=zeros(n);pred[sys.q]=qp;vel[sys.q]=vp
        rhs=f1+4/dt^2*sys.M*pred-sys.C*(vel-2/dt*pred)
        next=factor\rhs
        # Compensated linear residual correction; no alteration of physics.
        r=real.(accurate_residual(E,next,rhs));cand=next+factor\r
        norm(real.(accurate_residual(E,cand,rhs)),Inf)<norm(r,Inf) && (next=cand)
        anew=4/dt^2*(next[sys.q]-qp);vnew=vp+dt*anew/2
        dq=next[sys.q]-q;vbar=(vnew+v)/2
        work[step]=dot((f1[sys.q]+f[sys.q])/2,dq)
        loss[step]=dt*dot(vbar,sys.C[sys.q,sys.q]*vbar)
        x,v,a,f=next,vnew,anew,f1
        record!(step+1,x,v,a)
    end
    (;times=collect(0:nsteps)*dt,X,V,A,work,midpoint_darcy=loss,system=sys)
end

"Independent real-field quadrature: instantaneous energies, Darcy rate, and cell balance."
function conservative_instantaneous_budget(mesh,dm,x,v,mats;ps=1.,nq=5)
    all(iszero,imag.(x)) && all(iszero,imag.(v)) || error("instantaneous real fields required")
    positional=conservative_audit(mesh,dm,x,mats,0.;ps,nq)
    velocity=conservative_audit(mesh,dm,v,mats,1.;ps,nq)
    (;stored=2(positional.skeleton_energy+positional.fluid_energy),
      kinetic=2velocity.kinetic_energy,darcy_rate=2velocity.darcy_power,
      defect=positional.defect,activity=positional.activity,face_jump=positional.face_jump)
end

"""
Second-order L-stable SDIRK for stiff conservative Biot DAEs. Same initial and
boundary restrictions as integrate_conservative. Stage quadrature reports
physical work and Darcy loss separately; numerical_loss is the remaining
signed integration-energy defect. Never interpret it as Darcy dissipation.
"""
function integrate_conservative_sdirk(K,C,M,T;force=t->zeros(size(K,1)),dt,nsteps,q0=nothing,v0=nothing)
    isfinite(dt) && dt>0 && nsteps>=1 || throw(ArgumentError("invalid time grid"))
    s=conservative_transient_system(K,C,M,T);nq=length(s.q);np=length(s.p)
    q0===nothing && (q0=zeros(nq));v0===nothing && (v0=zeros(nq))
    function load(t)
        raw=conservative_real(force(t));length(raw)==size(K,1) || throw(DimensionMismatch("raw force"))
        reduced_load=transpose(s.T)*raw
        all(iszero,reduced_load[s.p]) || error("nonzero pressure/source load unsupported")
        reduced_load
    end
    f0=load(0.);ini=conservative_initial(s,q0,v0,f0)
    Mq=s.M[s.q,s.q];Cq=s.C[s.q,s.q];Kq=s.K[s.q,s.q];B=s.B;S=s.S
    Z=spzeros(nq,nq);Zp=spzeros(np,np);Qp=spzeros(nq,np);Iu=sparse(1:nq,1:nq,ones(nq))
    E=[Iu Z Qp;Z Mq Qp;transpose(Qp) transpose(Qp) Zp]
    L=[Z Iu Qp;-Kq -Cq -transpose(B);-B transpose(Qp) S]
    gamma=1-1/sqrt(2);D=sparse(E-gamma*dt*L);F=lu(D);Mf=lu(Mq)
    state=vcat(ini.x[s.q],ini.v,ini.x[s.p])
    nr=size(K,1);X=zeros(nsteps+1,nr);V=similar(X);A=similar(X)
    work=zeros(nsteps);loss=zeros(nsteps);numerical=zeros(nsteps)
    external(f)=vcat(zeros(nq),f[s.q],zeros(np))
    function rawstate(y)
        x=zeros(size(s.K,1));vel=zero(x);x[s.q]=y[1:nq];x[s.p]=y[2nq+1:end];vel[s.q]=y[nq+1:2nq]
        x,vel
    end
    function energy(y)
        x,v=rawstate(y)
        (dot(x,s.K*x)+dot(v,s.M*v))/2
    end
    function record!(j,y,f)
        x,v=rawstate(y);a=zero(x)
        a[s.q]=Mf\(f[s.q]-Cq*v[s.q]-Kq*x[s.q]-transpose(B)*x[s.p])
        X[j,:]=s.T*x;V[j,:]=s.T*v;A[j,:]=s.T*a
    end
    function solve_stage(rhs)
        y=F\rhs;r=real.(accurate_residual(D,y,rhs));candidate=y+F\r
        norm(real.(accurate_residual(D,candidate,rhs)),Inf)<norm(r,Inf) ? candidate : y
    end
    record!(1,state,f0)
    for j in 1:nsteps
        t=(j-1)*dt;f1=load(t+gamma*dt);f2=load(t+dt)
        g1=external(f1);g2=external(f2)
        y1=solve_stage(E*state+gamma*dt*g1)
        y2=solve_stage(E*state+(1-gamma)*dt*(L*y1+g1)+gamma*dt*g2)
        v1=y1[nq+1:2nq];v2=y2[nq+1:2nq]
        work[j]=dt*((1-gamma)*dot(f1[s.q],v1)+gamma*dot(f2[s.q],v2))
        loss[j]=dt*((1-gamma)*dot(v1,Cq*v1)+gamma*dot(v2,Cq*v2))
        numerical[j]=work[j]-loss[j]-(energy(y2)-energy(state))
        state=y2;record!(j+1,state,f2)
    end
    (;times=collect(0:nsteps)*dt,X,V,A,work,stage_darcy=loss,numerical_loss=numerical,system=s)
end
