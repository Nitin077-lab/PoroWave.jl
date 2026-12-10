# Continuum reference: translated compact pulse in eigenmodes of the 2x2
# longitudinal Biot PDE, not eigenvectors of the assembled FE operator.
wavepulse(s,w)=abs(s)<w ? cos(pi*s/(2w))^4 : 0.
wavepulse_d(s,w)=abs(s)<w ? -2pi/w*cos(pi*s/(2w))^3*sin(pi*s/(2w)) : 0.

function wave_fixture(nx,mode;right=:radiation,L=8.,width=.8,x0=2.)
    m=Biot(G=2.,nu=.25,n=.3,rho_s=2.,rho_f=1.,alpha=.8,invM=.2,kD=Inf,g=1.,tau=1.4)
    continuum=P.conservative_normal_impedance(m)
    speed=continuum.speeds[mode];a=continuum.modes[:,mode];a/=a[1];a*=1e-3
    mesh=P.rect_mesh(0.,L,0.,1.,nx,1);dm=P.conservative_rt1_dofs(mesh);c=P.Constraints()
    # Plane strain longitudinal propagation: suppress transverse skeleton motion;
    # top/bottom no relative normal flow. These sides are symmetry, not a surface.
    for k in axes(mesh.X,2);P.fix!(c,dm.U[2,k]);end
    radiating=Tuple{Int,Int}[]
    for o in dm.owners
        length(o)==1 || continue
        e,j=only(o)
        if j in (1,3) || (j==2 && right==:fixed)
            for d in dm.F[2j-1:2j,e];P.fix!(c,d);end
        elseif j==4 || (j==2 && right==:radiation)
            push!(radiating,(e,j))
        end
    end
    right in (:radiation,:fixed,:free) || error("unknown boundary")
    if right==:fixed
        for k in mesh.sets[:right];P.fix!(c,dm.U[1,k]);end
    end
    T,g=P.conservative_transformation(dm,c);K,C,M=P.conservative_KCM(mesh,dm,[m];ps=2.)
    Cr=P.conservative_normal_radiation(mesh,dm,[m],radiating)
    sys=P.conservative_transient_system(K,C+Cr,M,T)
    # Consistent mass projection of analytic displacement and velocity. This is
    # discretization, not reference fitting; pressure follows its algebraic row.
    b=zeros(dm.n);bv=zero(b)
    for e in axes(mesh.E,2)
        nd=mesh.E[:,e];X=mesh.X[:,nd];signs=vcat(dm.signs[:,e],ones(4))
        rd=vcat(dm.F[:,e],dm.interior[:,e])
        for (xi,eta,w) in P.gauss2d(6)
            R,_,N,_,dj=P.rt1_values(X,xi,eta);x=(X*N)[1]
            f=wavepulse(x-x0,width);v=-speed*wavepulse_d(x-x0,width)
            for (dest,value) in ((b,f),(bv,v))
                target=continuum.R*a*value
                for k in 1:9;dest[dm.U[1,nd[k]]]+=N[k]*target[1]*w*dj;end
                dest[rd]+=(R[1,:].*signs)*target[2]*w*dj
            end
        end
    end
    q0=sys.M[sys.q,sys.q]\(transpose(T)*b)[sys.q]
    v0=sys.M[sys.q,sys.q]\(transpose(T)*bv)[sys.q]
    (;m,mesh,dm,T,K,C,M,Cr,sys,q0,v0,continuum,speed,a,L,width,x0,nx,right)
end

function wave_exact(f,x,t)
    incoming=wavepulse(x-f.x0-f.speed*t,f.width)
    di=wavepulse_d(x-f.x0-f.speed*t,f.width)
    s=f.right==:free ? 1. : f.right==:fixed ? -1. : 0.
    # Reflected leftgoing pulse from x=L, before any second boundary return.
    reflected=wavepulse(2f.L-x-f.x0-f.speed*t,f.width)
    dr=wavepulse_d(2f.L-x-f.x0-f.speed*t,f.width)
    q=f.a*(incoming+s*reflected)
    p=-(f.m.alpha*f.a[1]+f.a[2])/f.m.invM*(di-s*dr)
    (;u=q[1],r=q[2],p)
end

function wave_observe(f,run;xrec=5.,window_boundary=f.L)
    e=clamp(floor(Int,xrec/f.L*f.nx)+1,1,f.nx);xi=2(xrec-(e-1)*f.L/f.nx)/(f.L/f.nx)-1
    u=Float64[];p=Float64[];ue=Float64[];pe=Float64[]
    for (j,t) in enumerate(run.times)
        v=P.conservative_fields(f.mesh,f.dm,run.X[j,:],e,xi,0.;ps=2.)
        ex=wave_exact(f,xrec,t);push!(u,real(v.U[1]));push!(p,real(v.p));push!(ue,ex.u);push!(pe,ex.p)
    end
    ti=(xrec-f.x0)/f.speed;tr=(2window_boundary-xrec-f.x0)/f.speed
    iw=findall(t->abs(t-ti)<=1.5f.width/f.speed,run.times)
    rw=findall(t->abs(t-tr)<=1.5f.width/f.speed,run.times)
    normu=maximum(abs,ue[iw]);normp=maximum(abs,pe[iw])
    E=Float64[];maxcell=jump=rate_mismatch=0.
    for j in unique(round.(Int,range(1,length(run.times);length=9)))
        b=P.conservative_instantaneous_budget(f.mesh,f.dm,run.X[j,:],run.V[j,:],[f.m];ps=2.)
        push!(E,b.stored+b.kinetic);maxcell=max(maxcell,maximum(abs,b.defect));jump=max(jump,b.face_jump)
    end
    # Matrix energy every time; independent field quadrature verifies nine frames.
    sr=run.system;Es=zeros(length(run.times));Q=sr.K[sr.q,sr.q]
    for j in eachindex(Es)
        y=transpose(sr.T)*run.X[j,:] # T is pure coordinate selection here
        v=transpose(sr.T)*run.V[j,:];pr=y[sr.p]
        Es[j]=(dot(v[sr.q],sr.M[sr.q,sr.q]*v[sr.q])+dot(y[sr.q],Q*y[sr.q])+dot(pr,sr.S*pr))/2
    end
    ix=unique(round.(Int,range(1,length(run.times);length=9)))
    quadrature_error=maximum(abs.(E-Es[ix]))/Es[1]
    eb=maximum(abs.(Es.-Es[1].+vcat(0.,cumsum(run.midpoint_darcy+run.midpoint_radiation))))/Es[1]
    (;u,p,ue,pe,times=run.times,
      metrics=(U_L2=norm(u-ue)/norm(ue),p_L2=norm(p-pe)/norm(pe),
      U_peak=maximum(abs.(u-ue))/normu,p_peak=maximum(abs.(p-pe))/normp,
      U_return_amplitude=maximum(abs,u[rw])/normu,p_return_amplitude=maximum(abs,p[rw])/normp,
      arrival_U_error=abs(run.times[argmax(abs.(u[iw]))+first(iw)-1]-ti),
      energy_identity=eb,energy_quadrature=quadrature_error,cell_defect=maxcell,face_jump=jump,
      Darcy=sum(run.midpoint_darcy),outgoing_energy=sum(run.midpoint_radiation),initial_energy=Es[1],remaining_energy=Es[end]))
end
