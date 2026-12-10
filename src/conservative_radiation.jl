# Normal-incidence radiation for the conservative branch. This is NOT a
# broadband viscous, oblique-incidence or Rayleigh absorbing boundary.

"""
Continuum longitudinal mass/stiffness and lossless normal impedance in (u_n,r_n).
r=n(W-U). Z is symmetric positive definite and satisfies Z R^-1 Z = H.
Only the zero-Darcy model is supported: finite-drag radiation needs memory.
"""
function conservative_normal_impedance(m::Biot)
    isfinite(m.invM) && m.invM>0 || throw(ArgumentError("positive finite storage required"))
    isinf(m.kD) && m.kD>0 || throw(ArgumentError("lossless normal impedance requires kD=Inf; not a viscous absorber"))
    R=[density(m) m.rho_f; m.rho_f m.rho_f*m.tau/m.n]
    H=[lame(m)+2m.G+m.alpha^2/m.invM m.alpha/m.invM; m.alpha/m.invM 1/m.invM]
    isposdef(Symmetric(R)) && isposdef(Symmetric(H)) || throw(ArgumentError("nonpositive wave energy"))
    ev=eigen(Symmetric(H),Symmetric(R));c=sqrt.(ev.values);V=ev.vectors
    Z=R*V*Diagonal(c)*transpose(V)*R
    (;R,H,speeds=c,modes=V,Z=(Z+transpose(Z))/2)
end

"""
Assemble boundary damping for selected exterior (element,local-face) pairs.
Generalized normal traction = -Z*(solid normal velocity, relative fluid flux).
Only normal components are absorbed; tangential motion is NOT qualified.
Keep this matrix separate from physical Darcy C in energy reporting.
"""
function conservative_normal_radiation(mesh,dm,mats,faces;nq=4)
    dm isa ConservativeRT1Dofs || throw(ArgumentError("RT1 boundary implementation required"))
    nq>=3 || throw(ArgumentError("boundary quadrature must be at least 3"))
    length(unique(faces))==length(faces) || throw(ArgumentError("duplicate boundary face"))
    exterior=Set(only(o) for o in dm.owners if length(o)==1)
    ii=Int[];jj=Int[];vv=Float64[];gx,gw=gauss1d(nq)
    for (e,j) in faces
        (e,j) in exterior || throw(ArgumentError("radiation requires exterior faces"))
        Z=conservative_normal_impedance(mats[mesh.mat[e]]).Z
        nd=mesh.E[:,e];X=mesh.X[:,nd];ds=vcat(vec(dm.U[:,nd]),dm.F[:,e],dm.interior[:,e])
        signs=vcat(dm.signs[:,e],ones(4));Ce=zeros(30,30)
        for (s,w) in zip(gx,gw)
            xi,eta=j==1 ? (s,-1.) : j==2 ? (1.,s) : j==3 ? (s,1.) : (-1.,s)
            R,_,N,dN,_=rt1_values(X,xi,eta);t=X*dN[j in (1,3) ? 1 : 2,:]
            normal=j in (1,2) ? [t[2],-t[1]] : [-t[2],t[1]]
            jac=norm(normal);n=normal/jac;Q=zeros(2,30)
            for a in 1:9,k in 1:2;Q[1,2a-2+k]=n[k]*N[a];end
            Q[2,19:30]=vec(transpose(n)*R).*signs
            Ce+=transpose(Q)*Z*Q*w*jac
        end
        for b in 1:30,a in 1:30
            push!(ii,ds[a]);push!(jj,ds[b]);push!(vv,Ce[a,b])
        end
    end
    sparse(ii,jj,vv,dm.n,dm.n)
end

"Average acceleration with separate physical Darcy and boundary-outflow accounting."
function integrate_conservative_radiating(K,C,M,T,Cr;kwargs...)
    size(Cr)==size(C) || throw(DimensionMismatch("radiation matrix"))
    norm(Cr-transpose(Cr))<=1e-12*max(norm(Cr),1e-30) || throw(ArgumentError("symmetric radiation matrix required"))
    run=integrate_conservative(K,C+Cr,M,T;kwargs...)
    darcy=zeros(length(run.times)-1);outflow=similar(darcy)
    for j in eachindex(darcy)
        v=(run.V[j,:]+run.V[j+1,:])/2;dt=run.times[j+1]-run.times[j]
        darcy[j]=dt*dot(v,C*v);outflow[j]=dt*dot(v,Cr*v)
    end
    merge(run,(midpoint_darcy=darcy,midpoint_radiation=outflow))
end
