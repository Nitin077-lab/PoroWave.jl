# Experimental full-dynamic U-r-p branch, r=n(W-U), time convention exp(-i omega t).
# Q9 continuous solid / RT0 normal-continuous relative displacement / cell P0 pressure.
# Explicitly separate from production DRM/PML, liners and transient integration.
struct ConservativeDofs
    U::Matrix{Int}
    F::Matrix{Int}        # global face unknown, integral of r dot first owner's outward normal
    signs::Matrix{Float64}
    P::Vector{Int}
    owners::Vector{Vector{Tuple{Int,Int}}}
    n::Int
end

const RT_EDGES = ((1,2),(2,3),(3,4),(4,1))
function conservative_dofs(mesh::Mesh)
    size(mesh.E,1)==9 || error("conservative prototype requires Q9 geometry")
    all(==(:interior),mesh.region) || error("conservative prototype excludes PML/DRM")
    nn=size(mesh.X,2); ne=size(mesh.E,2)
    U=reshape(collect(1:2nn),2,nn); F=zeros(Int,4,ne); signs=ones(4,ne)
    lookup=Dict{Tuple{Int,Int},Int}(); owners=Vector{Tuple{Int,Int}}[]
    for e in 1:ne
        nodes=mesh.E[:,e]; X=mesh.X[:,nodes]
        scale=maximum(norm(X[:,a]-X[:,b]) for (a,b) in RT_EDGES)
        for (j,(a,b)) in enumerate(RT_EDGES)
            norm(X[:,j+4]-(X[:,a]+X[:,b])/2)<=1e-11*scale || error("RT0 prototype requires straight bilinear edges")
        end
        norm(X[:,9]-sum(X[:,1:4];dims=2)[:]/4)<=1e-11*scale || error("RT0 prototype requires bilinear geometry")
        for (xi,eta) in ((-1.,-1.),(1.,-1.),(1.,1.),(-1.,1.))
            _,dN=shape_q9(xi,eta); dj,_=jacobian(X,dN)
            dj>0 || error("inverted or degenerate conservative element")
        end
        for (j,(a,b)) in enumerate(RT_EDGES)
            key=minmax(nodes[a],nodes[b]); id=get(lookup,key,0)
            if id==0
                push!(owners,[(e,j)]); id=length(owners); lookup[key]=id
            else
                length(owners[id])==1 || error("nonmanifold face")
                eo,jo=only(owners[id]); ao,bo=RT_EDGES[jo]
                mesh.E[ao,eo]==nodes[b] && mesh.E[bo,eo]==nodes[a] || error("inconsistent edge orientation")
                mesh.E[jo+4,eo]==nodes[j+4] || error("nonconforming edge midpoint")
                signs[j,e]=-1; push!(owners[id],(e,j))
            end
            F[j,e]=2nn+id
        end
    end
    pd=collect(2nn+length(owners)+1:2nn+length(owners)+ne)
    ConservativeDofs(U,F,signs,pd,owners,last(pd))
end

# Each reference basis has unit integrated outward flux on its own edge.
function rt0_values(X,xi,eta)
    N,dN=shape_q9(xi,eta); J=X*transpose(dN); dj=det(J)
    dj>0 || error("nonpositive Piola Jacobian")
    Rh=[0. (xi+1)/4 0. (xi-1)/4; (eta-1)/4 0. (eta+1)/4 0.]
    R=J*Rh/dj
    R,fill(1/(4dj),4),N,dN,dj
end

function conservative_matrix(mesh,dm::ConservativeDofs,mats,omega;ps=1.,nq=4)
    all(relative_inertia,mats) || throw(ArgumentError("up is supported only by the mixed frequency-domain solver"))
    omega>0 && isfinite(omega) || error("positive harmonic frequency required")
    ps>0 && isfinite(ps) || error("positive pressure scale required")
    nq>=3 || error("at least three quadrature points per direction required")
    ii=Int[]; jj=Int[]; vv=ComplexF64[]
    for e in axes(mesh.E,2)
        m=mats[mesh.mat[e]]
        m isa Biot && isfinite(m.invM) && m.invM>=0 || error("finite-storage or incompressible Biot soil required")
        0<m.n<1 && m.kD>0 && m.G>0 && m.rho_s>0 && m.rho_f>0 || error("invalid material")
        require_constant_drag(m, "The conservative reference element")
        nodes=mesh.E[:,e]; X=mesh.X[:,nodes]; s=dm.signs[:,e]
        S=zeros(ComplexF64,23,23)
        for (xi,eta,w) in gauss2d(nq)
            R,divR,N,dN,dj=rt0_values(X,xi,eta); R=R*Diagonal(s); divR=divR.*s
            _,dx=jacobian(X,dN); wt=w*dj
            Nu=zeros(2,18); B=zeros(3,18); du=zeros(18)
            for a in 1:9
                Nu[1,2a-1]=N[a]; Nu[2,2a]=N[a]
                B[1,2a-1]=dx[1,a]; B[2,2a]=dx[2,a]
                B[3,2a-1]=dx[2,a]; B[3,2a]=dx[1,a]
                du[2a-1]=dx[1,a]; du[2a]=dx[2,a]
            end
            lam=lame(m); D=[lam+2m.G lam 0.;lam lam+2m.G 0.;0. 0. m.G]
            S[1:18,1:18]+=(transpose(B)*D*B-omega^2*density(m)*transpose(Nu)*Nu)*wt
            cross=-omega^2*m.rho_f*transpose(Nu)*R*wt
            S[1:18,19:22]+=cross; S[19:22,1:18]+=transpose(cross)
            S[19:22,19:22]-=(omega^2*m.tau*m.rho_f/m.n+im*omega*m.rho_f*m.g/m.kD)*transpose(R)*R*wt
            S[1:18,23]-=ps*m.alpha*du*wt; S[23,1:18]-=ps*m.alpha*du*wt
            S[19:22,23]-=ps*divR*wt; S[23,19:22]-=ps*divR*wt
            S[23,23]-=ps^2*m.invM*wt
        end
        ds=vcat(vec(dm.U[:,nodes]),dm.F[:,e],dm.P[e])
        for b in 1:23,a in 1:23
            push!(ii,ds[a]);push!(jj,ds[b]);push!(vv,S[a,b])
        end
    end
    sparse(ii,jj,vv,dm.n,dm.n)
end

# Fixed-only/MPC solid constraints can reuse the existing elimination. There are no nodal W/p DOFs.
function conservative_transformation(dm::ConservativeDofs,c::Constraints)
    isempty(c.sealed) && isempty(c.slip) || error("use face-flux constraints, not nodal seal/slip")
    nn=size(dm.U,2)
    transformation(DofMap(dm.U,zeros(Int,2,nn),zeros(Int,nn),dm.n),c)
end

function conservative_fields(mesh,dm::ConservativeDofs,z,e,xi,eta;ps=1.)
    nodes=mesh.E[:,e]; X=mesh.X[:,nodes]
    R,divR,N,dN,dj=rt0_values(X,xi,eta); _,dx=jacobian(X,dN)
    ue=z[dm.U[:,nodes]]; coeff=dm.signs[:,e].*z[dm.F[:,e]]
    (;position=X*N,U=ue*N,gU=ue*transpose(dx),r=R*coeff,
      divr=sum(divR.*coeff),p=ps*z[dm.P[e]],detJ=dj)
end

# Audit uses direct face/volume quadrature of fields, not the assembled pressure row.
function conservative_audit(mesh,dm,z,mats,omega;ps=1.,nq=5)
    ne=size(mesh.E,2); storage=zeros(ComplexF64,ne); faces=zeros(ComplexF64,4,ne)
    Es=Ef=Ek=loss=0.; gx,gw=gauss1d(nq)
    for e in 1:ne
        m=mats[mesh.mat[e]]; X=mesh.X[:,mesh.E[:,e]]
        for (xi,eta,w) in gauss2d(nq)
            f=conservative_fields(mesh,dm,z,e,xi,eta;ps); wt=w*f.detJ
            dil=tr(f.gU); eps=(f.gU+transpose(f.gU))/2
            storage[e]+=(m.alpha*dil+m.invM*f.p)*wt
            Es+=(lame(m)*abs2(dil)+2m.G*sum(abs2,eps))*wt/4
            Ef+=m.invM*abs2(f.p)*wt/4
            Ek+=omega^2*(density(m)*sum(abs2,f.U)+2m.rho_f*real(dot(f.U,f.r))+m.tau*m.rho_f/m.n*sum(abs2,f.r))*wt/4
            loss+=omega^2*m.rho_f*m.g/m.kD*sum(abs2,f.r)*wt/2
        end
        for j in 1:4, (s,w) in zip(gx,gw)
            xi,eta=j==1 ? (s,-1.) : j==2 ? (1.,s) : j==3 ? (s,1.) : (-1.,s)
            f=conservative_fields(mesh,dm,z,e,xi,eta;ps); _,dN=shape_q9(xi,eta)
            t=X*dN[j in (1,3) ? 1 : 2,:]
            normal=j in (1,2) ? [t[2],-t[1]] : [-t[2],t[1]]
            faces[j,e]+=sum(f.r.*normal)*w
        end
    end
    outward=vec(sum(faces;dims=1)); defect=storage+outward
    activity=sum(abs,storage)+sum(abs,outward)
    jump=maximum((abs(faces[o[1][2],o[1][1]]+faces[o[2][2],o[2][1]]) for o in dm.owners if length(o)==2);init=0.)
    (;storage,faces,outward,defect,activity,closure=activity==0 ? 0. : sum(abs,defect)/activity,
      face_jump=jump,skeleton_energy=Es,fluid_energy=Ef,kinetic_energy=Ek,darcy_power=loss)
end

# Higher-order conservative branch: RT1 = Q(2,1) x Q(1,2), DG-Q1 pressure.
# Two normal trace values per face at two-point Gauss locations, plus four
# cell-interior reference-vector values. Face unknowns are Piola flux densities
# per reference edge coordinate (not point velocities in physical coordinates).
struct ConservativeRT1Dofs
    U::Matrix{Int}
    F::Matrix{Int}
    signs::Matrix{Float64}
    interior::Matrix{Int}
    P::Matrix{Int}
    owners::Vector{Vector{Tuple{Int,Int}}}
    n::Int
end
const RT_EDGE_PARAMETER_ENDS=((1,2),(2,3),(4,3),(1,4))
function conservative_rt1_dofs(mesh::Mesh)
    low=conservative_dofs(mesh); nn=size(mesh.X,2); ne=size(mesh.E,2); nf=length(low.owners)
    F=zeros(Int,8,ne); signs=ones(8,ne)
    for (id,owners) in enumerate(low.owners)
        eo,jo=first(owners); ao,bo=RT_EDGE_PARAMETER_ENDS[jo]
        for (e,j) in owners
            a,b=RT_EDGE_PARAMETER_ENDS[j]
            same=mesh.E[a,e]==mesh.E[ao,eo] && mesh.E[b,e]==mesh.E[bo,eo]
            reverse=mesh.E[a,e]==mesh.E[bo,eo] && mesh.E[b,e]==mesh.E[ao,eo]
            same || reverse || error("inconsistent RT1 edge parameterization")
            for k in 1:2
                F[2j-2+k,e]=2nn+2id-2+(same ? k : 3-k)
                signs[2j-2+k,e]=(e==eo ? 1. : -1.)
            end
        end
    end
    offset=2nn+2nf
    interior=reshape(collect(offset+1:offset+4ne),4,ne); offset+=4ne
    pd=reshape(collect(offset+1:offset+4ne),4,ne)
    ConservativeRT1Dofs(low.U,F,signs,interior,pd,low.owners,offset+4ne)
end

function rt1_values(X,xi,eta)
    N,dN=shape_q9(xi,eta); J=X*transpose(dN); dj=det(J)
    dj>0 || error("nonpositive Piola Jacobian")
    lx=((1-sqrt(3)*xi)/2,(1+sqrt(3)*xi)/2)
    ly=((1-sqrt(3)*eta)/2,(1+sqrt(3)*eta)/2)
    Rh=zeros(2,12); dh=zeros(12)
    for k in 1:2
        Rh[2,k]=-eta*(eta-1)/2*lx[k]; dh[k]=-(eta-.5)*lx[k]
        Rh[1,2+k]=xi*(xi+1)/2*ly[k]; dh[2+k]=(xi+.5)*ly[k]
        Rh[2,4+k]=eta*(eta+1)/2*lx[k]; dh[4+k]=(eta+.5)*lx[k]
        Rh[1,6+k]=-xi*(xi-1)/2*ly[k]; dh[6+k]=-(xi-.5)*ly[k]
        Rh[1,8+k]=(1-xi^2)*ly[k]; dh[8+k]=-2xi*ly[k]
        Rh[2,10+k]=(1-eta^2)*lx[k]; dh[10+k]=-2eta*lx[k]
    end
    J*Rh/dj,dh/dj,N,dN,dj
end

function conservative_matrix(mesh,dm::ConservativeRT1Dofs,mats,omega;ps=1.,nq=4)
    all(relative_inertia,mats) || throw(ArgumentError("up is supported only by the mixed frequency-domain solver"))
    omega>0 && isfinite(omega) || error("positive harmonic frequency required")
    ps>0 && isfinite(ps) || error("positive pressure scale required")
    nq>=3 || error("at least three quadrature points per direction required")
    ii=Int[]; jj=Int[]; vv=ComplexF64[]
    for e in axes(mesh.E,2)
        m=mats[mesh.mat[e]]
        m isa Biot && isfinite(m.invM) && m.invM>=0 || error("finite-storage or incompressible Biot soil required")
        0<m.n<1 && m.kD>0 && m.G>0 && m.rho_s>0 && m.rho_f>0 || error("invalid material")
        require_constant_drag(m, "The conservative reference element")
        nodes=mesh.E[:,e]; X=mesh.X[:,nodes]; s=vcat(dm.signs[:,e],ones(4))
        S=zeros(ComplexF64,34,34)
        for (xi,eta,w) in gauss2d(nq)
            R,divR,N,dN,dj=rt1_values(X,xi,eta); R=R*Diagonal(s); divR=divR.*s
            Np=shape_q1(xi,eta); _,dx=jacobian(X,dN); wt=w*dj
            Nu=zeros(2,18); B=zeros(3,18); du=zeros(18)
            for a in 1:9
                Nu[1,2a-1]=N[a]; Nu[2,2a]=N[a]
                B[1,2a-1]=dx[1,a]; B[2,2a]=dx[2,a]
                B[3,2a-1]=dx[2,a]; B[3,2a]=dx[1,a]
                du[2a-1]=dx[1,a]; du[2a]=dx[2,a]
            end
            lam=lame(m); D=[lam+2m.G lam 0.;lam lam+2m.G 0.;0. 0. m.G]
            S[1:18,1:18]+=(transpose(B)*D*B-omega^2*density(m)*transpose(Nu)*Nu)*wt
            cross=-omega^2*m.rho_f*transpose(Nu)*R*wt
            S[1:18,19:30]+=cross; S[19:30,1:18]+=transpose(cross)
            S[19:30,19:30]-=(omega^2*m.tau*m.rho_f/m.n+im*omega*m.rho_f*m.g/m.kD)*transpose(R)*R*wt
            up=-ps*m.alpha*du*transpose(Np)*wt; rp=-ps*divR*transpose(Np)*wt
            S[1:18,31:34]+=up; S[31:34,1:18]+=transpose(up)
            S[19:30,31:34]+=rp; S[31:34,19:30]+=transpose(rp)
            S[31:34,31:34]-=ps^2*m.invM*Np*transpose(Np)*wt
        end
        ds=vcat(vec(dm.U[:,nodes]),dm.F[:,e],dm.interior[:,e],dm.P[:,e])
        for b in 1:34,a in 1:34
            push!(ii,ds[a]);push!(jj,ds[b]);push!(vv,S[a,b])
        end
    end
    sparse(ii,jj,vv,dm.n,dm.n)
end
function conservative_transformation(dm::ConservativeRT1Dofs,c::Constraints)
    isempty(c.sealed) && isempty(c.slip) || error("use face-flux constraints, not nodal seal/slip")
    nn=size(dm.U,2)
    transformation(DofMap(dm.U,zeros(Int,2,nn),zeros(Int,nn),dm.n),c)
end
function conservative_fields(mesh,dm::ConservativeRT1Dofs,z,e,xi,eta;ps=1.)
    nodes=mesh.E[:,e]; X=mesh.X[:,nodes]
    R,divR,N,dN,dj=rt1_values(X,xi,eta); _,dx=jacobian(X,dN)
    ue=z[dm.U[:,nodes]]; coeff=vcat(dm.signs[:,e].*z[dm.F[:,e]],z[dm.interior[:,e]])
    (;position=X*N,U=ue*N,gU=ue*transpose(dx),r=R*coeff,
      divr=sum(divR.*coeff),p=ps*sum(shape_q1(xi,eta).*z[dm.P[:,e]]),detJ=dj)
end
