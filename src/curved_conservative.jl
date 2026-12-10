# Experimental curved, bonded-liner harmonic branch. Uses contravariant Piola
# RT1 relative displacement and reference-scalar DGQ1 pressure on Q9 geometry.
# Cell conservation is represented (constant pressure test); exact div-space
# inclusion and uniform parameter stability on nonaffine maps are NOT claimed.
# This branch deliberately excludes PML, DRM, slip, and transient lifting.

function curved_conservative_dofs(mesh::Mesh,mats;geometry_nq=7)
    size(mesh.E,1)==9 || error("Q9 isoparametric geometry required")
    all(==(:interior),mesh.region) || error("curved conservative branch excludes PML/DRM")
    all(m->m isa Biot || m isa Elastic,mats) || error("Biot soil and elastic liner only")
    ne=size(mesh.E,2);nn=size(mesh.X,2);U=reshape(collect(1:2nn),2,nn)
    owners=Vector{Tuple{Int,Int}}[];lookup=Dict{Tuple{Int,Int},Int}()
    solid_faces=Dict{Tuple{Int,Int},Vector{Tuple{Int,Int}}}()
    F=zeros(Int,8,ne);signs=ones(8,ne)
    for e in 1:ne
        nd=mesh.E[:,e];X=mesh.X[:,nd]
        # Bonded solid continuity includes liner/liner and soil/liner faces.
        # Coincident but unshared nodes are not silently interpreted as bonded.
        for (j,(a,b)) in enumerate(RT_EDGES)
            key=minmax(nd[a],nd[b]);os=get!(solid_faces,key,Tuple{Int,Int}[])
            length(os)<2 || error("nonmanifold solid face")
            if !isempty(os)
                eo,jo=only(os);ao,bo=RT_EDGES[jo]
                mesh.E[ao,eo]==nd[b] && mesh.E[bo,eo]==nd[a] || error("inconsistent solid face orientation")
                mesh.E[jo+4,eo]==nd[j+4] || error("nonconforming bonded solid face midpoint")
            end
            push!(os,(e,j))
        end
        for (xi,eta,_) in vcat(gauss2d(geometry_nq),[(a,b,0.) for a in (-1.,0.,1.) for b in (-1.,0.,1.)])
            _,dN=shape_q9(xi,eta)
            det(X*transpose(dN))>0 || error("nonpositive sampled geometry Jacobian")
        end
        mats[mesh.mat[e]] isa Biot || continue
        for (j,(a,b)) in enumerate(RT_EDGES)
            key=minmax(nd[a],nd[b]);id=get(lookup,key,0)
            if id==0
                push!(owners,[(e,j)]);id=length(owners);lookup[key]=id
            else
                length(owners[id])==1 || error("nonmanifold soil face")
                eo,jo=only(owners[id]);ao,bo=RT_EDGES[jo]
                mesh.E[ao,eo]==nd[b] && mesh.E[bo,eo]==nd[a] || error("inconsistent face orientation")
                mesh.E[jo+4,eo]==nd[j+4] || error("nonconforming curved face midpoint")
                push!(owners[id],(e,j))
            end
        end
    end
    for (id,os) in enumerate(owners)
        eo,jo=first(os);ao,bo=RT_EDGE_PARAMETER_ENDS[jo]
        for (e,j) in os
            a,b=RT_EDGE_PARAMETER_ENDS[j]
            same=mesh.E[a,e]==mesh.E[ao,eo] && mesh.E[b,e]==mesh.E[bo,eo]
            reverse=mesh.E[a,e]==mesh.E[bo,eo] && mesh.E[b,e]==mesh.E[ao,eo]
            same || reverse || error("inconsistent curved face parameterization")
            for k in 1:2
                F[2j-2+k,e]=2nn+2id-2+(same ? k : 3-k)
                signs[2j-2+k,e]=e==eo ? 1. : -1.
            end
        end
    end
    interior=zeros(Int,4,ne);pressure=zeros(Int,4,ne);offset=2nn+2length(owners)
    for e in 1:ne
        mats[mesh.mat[e]] isa Biot || continue
        interior[:,e]=collect(offset+1:offset+4);offset+=4
        pressure[:,e]=collect(offset+1:offset+4);offset+=4
    end
    ConservativeRT1Dofs(U,F,signs,interior,pressure,owners,offset)
end

function curved_conservative_matrix(mesh,dm::ConservativeRT1Dofs,mats,omega;ps=1.,nq=5)
    all(relative_inertia,mats) || throw(ArgumentError("up is supported only by the mixed frequency-domain solver"))
    omega>0 && isfinite(omega) || error("positive harmonic frequency required")
    ps>0 && isfinite(ps) && nq>=3 || error("positive pressure scale and adequate quadrature required")
    ii=Int[];jj=Int[];vv=ComplexF64[]
    for e in axes(mesh.E,2)
        m=mats[mesh.mat[e]];nd=mesh.E[:,e];X=mesh.X[:,nd]
        isfinite(m.G) && m.G>0 && isfinite(m.nu) && -1<m.nu<.5 || error("inadmissible plane-strain stiffness")
        if m isa Elastic
            isfinite(m.rho) && m.rho>0 || error("positive finite liner density required")
            S=elastic_matrix(X,m,omega;nq);ds=vec(dm.U[:,nd])
        else
            m isa Biot && isfinite(m.invM) && m.invM>=0 || error("finite-storage or incompressible Biot material required")
            require_constant_drag(m, "The conservative reference element")
            0<m.n<1 && m.kD>0 && isfinite(m.rho_s) && m.rho_s>0 && isfinite(m.rho_f) && m.rho_f>0 || error("invalid material")
            isfinite(m.alpha) && 0<=m.alpha<=1 && isfinite(m.g) && m.g>0 && isfinite(m.tau) && m.tau>=1 || error("inadmissible Biot coupling, drag or tortuosity")
            S=zeros(ComplexF64,34,34);orientation=vcat(dm.signs[:,e],ones(4))
            for (xi,eta,w) in gauss2d(nq)
                R,divR,N,dN,dj=rt1_values(X,xi,eta)
                R=R*Diagonal(orientation);divR=divR.*orientation
                Np=shape_q1(xi,eta);_,dx=jacobian(X,dN);wt=w*dj
                Nu=zeros(2,18);B=zeros(3,18);du=zeros(18)
                for a in 1:9
                    Nu[1,2a-1]=N[a];Nu[2,2a]=N[a]
                    B[1,2a-1]=dx[1,a];B[2,2a]=dx[2,a]
                    B[3,2a-1]=dx[2,a];B[3,2a]=dx[1,a]
                    du[2a-1]=dx[1,a];du[2a]=dx[2,a]
                end
                lam=lame(m);D=[lam+2m.G lam 0.;lam lam+2m.G 0.;0. 0. m.G]
                S[1:18,1:18]+=(transpose(B)*D*B-omega^2*density(m)*transpose(Nu)*Nu)*wt
                cross=-omega^2*m.rho_f*transpose(Nu)*R*wt
                S[1:18,19:30]+=cross;S[19:30,1:18]+=transpose(cross)
                S[19:30,19:30]-=(omega^2*m.tau*m.rho_f/m.n+im*omega*m.rho_f*m.g/m.kD)*transpose(R)*R*wt
                up=-ps*m.alpha*du*transpose(Np)*wt;rp=-ps*divR*transpose(Np)*wt
                S[1:18,31:34]+=up;S[31:34,1:18]+=transpose(up)
                S[19:30,31:34]+=rp;S[31:34,19:30]+=transpose(rp)
                S[31:34,31:34]-=ps^2*m.invM*Np*transpose(Np)*wt
            end
            ds=vcat(vec(dm.U[:,nd]),dm.F[:,e],dm.interior[:,e],dm.P[:,e])
        end
        for b in eachindex(ds),a in eachindex(ds)
            push!(ii,ds[a]);push!(jj,ds[b]);push!(vv,S[a,b])
        end
    end
    sparse(ii,jj,vv,dm.n,dm.n)
end

function curved_conservative_fields(mesh,dm,z,mats,e,xi,eta;ps=1.)
    if mats[mesh.mat[e]] isa Biot
        return conservative_fields(mesh,dm,z,e,xi,eta;ps)
    end
    nd=mesh.E[:,e];X=mesh.X[:,nd];N,dN=shape_q9(xi,eta);dj,dx=jacobian(X,dN)
    ue=z[dm.U[:,nd]]
    (;position=X*N,U=ue*N,gU=ue*transpose(dx),r=zeros(ComplexF64,2),divr=0im,p=0im,detJ=dj)
end

# Direct quadrature of actual fields and face traces; no use of assembled pressure rows.
function curved_conservative_balance(mesh,dm,z,mats;ps=1.,nq=7)
    ne=size(mesh.E,2);storage=zeros(ComplexF64,ne);faces=zeros(ComplexF64,4,ne)
    gx,gw=gauss1d(nq)
    for e in 1:ne
        m=mats[mesh.mat[e]];m isa Biot || continue
        X=mesh.X[:,mesh.E[:,e]]
        for (xi,eta,w) in gauss2d(nq)
            f=curved_conservative_fields(mesh,dm,z,mats,e,xi,eta;ps)
            storage[e]+=(m.alpha*tr(f.gU)+m.invM*f.p)*w*f.detJ
        end
        for j in 1:4,(s,w) in zip(gx,gw)
            xi,eta=j==1 ? (s,-1.) : j==2 ? (1.,s) : j==3 ? (s,1.) : (-1.,s)
            f=curved_conservative_fields(mesh,dm,z,mats,e,xi,eta;ps);_,dN=shape_q9(xi,eta)
            tangent=X*dN[j in (1,3) ? 1 : 2,:]
            normal=j in (1,2) ? [tangent[2],-tangent[1]] : [-tangent[2],tangent[1]]
            faces[j,e]+=sum(f.r.*normal)*w
        end
    end
    outward=vec(sum(faces;dims=1));defect=storage+outward
    activity=sum(abs,storage)+sum(abs,outward)
    jump=maximum((abs(faces[a[2],a[1]]+faces[b[2],b[1]]) for os in dm.owners if length(os)==2 for (a,b) in ((os[1],os[2]),));init=0.)
    (;storage,faces,outward,defect,activity,closure=activity==0 ? 0. : sum(abs,defect)/activity,face_jump=jump)
end
