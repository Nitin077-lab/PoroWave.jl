function transient_fixture(;invM=.2,kD=.1,order=1)
    mesh=P.rect_mesh(0.,1.,0.,1.,2,1)
    m=Biot(G=2.,nu=.25,n=.3,rho_s=2.,rho_f=1.,alpha=.8,invM=invM,kD=kD,g=1.,tau=1.4)
    dm=order==1 ? P.conservative_rt1_dofs(mesh) : P.conservative_dofs(mesh)
    c=P.Constraints()
    for k in mesh.sets[:left],j in 1:2;P.fix!(c,dm.U[j,k]);end
    for owners in dm.owners
        length(owners)==1 || continue
        e,j=only(owners);j==2 && continue # drained right; other faces sealed
        for d in (order==1 ? dm.F[2j-1:2j,e] : [dm.F[j,e]]);P.fix!(c,d);end
    end
    T,g=P.conservative_transformation(dm,c)
    K,C,M=P.conservative_KCM(mesh,dm,[m];ps=2.)
    sys=P.conservative_transient_system(K,C,M,T)
    (;mesh,m,dm,T,K,C,M,sys)
end

# Independent reference: finite-storage condensation / incompressible nullspace.
# Time evolution uses a dense matrix exponential, not the Newmark recurrence.
function transient_reference(fix,load,omega,dt,nsteps;q0=zeros(length(fix.sys.q)),v0=zeros(length(fix.sys.q)))
    s=fix.sys;iq=s.q;ip=s.p;B=Matrix(s.B);Mq=Matrix(s.M[iq,iq]);Cq=Matrix(s.C[iq,iq]);Kq=Matrix(s.K[iq,iq])
    fq=(transpose(s.T)*load)[iq]
    if isempty(s.zero)
        Pmap=Matrix(s.S)\B;Z=Matrix{Float64}(I,length(iq),length(iq));Ks=Kq+transpose(B)*Pmap
    else
        isempty(s.finite) || error("reference currently all finite or all incompressible")
        Z=nullspace(B);Ks=transpose(Z)*Kq*Z
    end
    Ms=transpose(Z)*Mq*Z;Cs=transpose(Z)*Cq*Z;fs=transpose(Z)*fq;n=size(Z,2)
    L=zeros(2n+2,2n+2);L[1:n,n+1:2n]=Matrix{Float64}(I,n,n)
    L[n+1:2n,1:n]=-(Ms\Ks);L[n+1:2n,n+1:2n]=-(Ms\Cs)
    L[n+1:2n,2n+1]=Ms\fs
    L[2n+1,2n+2]=-omega;L[2n+2,2n+1]=omega
    state=vcat(transpose(Z)*q0,transpose(Z)*v0,[1.,0.]);E=exp(dt*L)
    X=zeros(nsteps+1,size(fix.K,1));V=similar(X)
    for j in 1:nsteps+1
        q=Z*state[1:n];v=Z*state[n+1:2n]
        if isempty(s.zero)
            p=Pmap*q
        else
            rhs=fq*state[2n+1]-Cq*v-Kq*q
            p=(B*(Mq\transpose(B)))\(B*(Mq\rhs))
        end
        raw=zeros(size(s.K,1));vel=zero(raw);raw[iq]=q;raw[ip]=p;vel[iq]=v
        X[j,:]=s.T*raw;V[j,:]=s.T*vel
        state=E*state
    end
    (;X,V,Z,Ks,Ms)
end
