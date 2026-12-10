"""
Experimental exact invM=0 reference for signed n=+/-2 cavity modes ONLY.

The exterior harmonic-pressure branch decays as r^-2; no n=0 pressure gauge
or logarithmic flux solution is supplied. exp(-i*omega*t), w=n*(W-u), total
stress, compression-positive p. No FE assembly or production mode helper.
Shared independent dispersion/traces and elastic-annulus lineage is explicit.
This source is unqualified until its separate checks pass.
"""
module IncompressibleN2CavityReference
using LinearAlgebra
include("biot_cavity.jl")
const B=BiotCavityReference
const Material=B.Material
const Liner=B.Liner
export Material,Liner,parameters,traces,solve_mode

function guard(m,omega,n,R)
    m.invM==0 && m.alpha>0 || error("Exact invM=0 with positive Biot alpha required")
    n in (-2,2) || error("Only signed n=+/-2 is supported; n=0 needs a different flux/gauge basis")
    isfinite(omega) && omega>0 && isfinite(R) && R>0 || error("Positive finite frequency and radius required")
end

"Direct zero-storage dispersion and harmonic-pressure identities (physical constituent limit uses alpha=1)."
function parameters(m,omega;bits=256)
    guard(m,omega,2,1.)
    128<=bits<=2048 || error("Supported precision is128..2048bits")
    setprecision(BigFloat,bits) do
        G,lam,al,n,rs,rf,tau,kD,g=BigFloat.((m.G,m.lambda,m.alpha,m.porosity,m.rho_s,m.rho_f,m.tau,m.conductivity,m.gravity))
        w=BigFloat(omega);rho=(1-n)*rs+n*rf;D=w^2*tau*rf/n+im*w*rf*g/kD
        A=al*D-w^2*rf
        abs(A)>eps(BigFloat)*max(abs(al*D),abs(w^2*rf)) || error("Degenerate harmonic-pressure eigenvector")
        gh=w^2*(rho-al*rf)/A;ph=w^2*rf+D*gh
        xc=(al^2*D+w^2*(rho-2al*rf))/(lam+2G)
        gc=(w^2*(rho-al*rf)-(lam+2G)*xc)/A;pc=w^2*rf+D*gc
        gs=-w^2*rf/D;xs=w^2*(rho+rf*gs)/G
        (;rho,D,A,omega=w,G,lambda=lam,alpha=al,precision_bits=bits,
          harmonic=(;k2=zero(xc),k=zero(xc),relative_ratio=gh,pressure=ph),
          compressional=(;k2=xc,k=B.outgoing(xc),relative_ratio=gc,pressure=pc),
          shear=(;k2=xs,k=B.outgoing(xs),relative_ratio=gs,pressure=zero(xs)),
          harmonic_mechanical_identity=al*ph-w^2*(rho+rf*gh))
    end
end

"Wall columns: harmonic pressure, finite-k P, S; ur,ut,srr,srt,p,wr,stt,wt."
function traces(m,omega,n::Integer,R;bits=256)
    guard(m,omega,n,R)
    d=parameters(m,omega;bits);columns=Vector{ComplexF64}[]
    for mode in (d.harmonic,d.compressional)
        f,fp,fpp=B.wall_radial(n,mode.k,R)
        x=ComplexF64(mode.k2);gamma=ComplexF64(mode.relative_ratio);p=ComplexF64(mode.pressure)
        ur=fp;ut=im*n*f/R
        rr=-m.lambda*x*f+2m.G*fpp-m.alpha*p*f
        rt=2m.G*im*n*(fp/R-f/R^2)
        tt=-m.lambda*x*f+2m.G*(fp/R-n^2*f/R^2)-m.alpha*p*f
        push!(columns,[ur,ut,rr,rt,p*f,gamma*ur,tt,gamma*ut])
    end
    f,fp,fpp=B.wall_radial(n,d.shear.k,R);gamma=ComplexF64(d.shear.relative_ratio)
    ur=im*n*f/R;ut=-fp;rr=2m.G*im*n*(fp/R-f/R^2)
    rt=m.G*(-fpp+fp/R-n^2*f/R^2)
    push!(columns,[ur,ut,rr,rt,0im,gamma*ur,-rr,gamma*ut])
    S=hcat(columns...);all(isfinite,S) || error("Nonfinite exact-limit modal traces")
    S
end

"""Bonded/slip elastic annulus, impermeable/free-draining, signed n2 only.
The caller supplies a compatible exact-limit incident mode and its provenance.
Per-row physical residuals remain visible after hydraulic Schur elimination.
"""
function solve_mode(m,omega,n::Integer,R,incident;liner,interface=:bonded,
                    hydraulic=:sealed,bits=256,annulus_tol=2e-12,matrix_observer=nothing)
    guard(m,omega,n,R)
    length(incident)==8 && all(isfinite,incident) || error("Eight finite compatible incident traces required")
    interface in (:bonded,:slip) && hydraulic in (:sealed,:draining) || error("Unsupported interface/hydraulic condition")
    liner isa Liner && R>liner.inner_radius || error("Matched positive-thickness elastic annulus required")
    S=traces(m,omega,n,R;bits);ann=B.annulus_basis(liner,omega,n,R;tol=annulus_tol)
    L=ann.basis;inc=ComplexF64.(incident);A=zeros(ComplexF64,5,5);b=zeros(ComplexF64,5)
    if interface===:bonded
        A[1:4,1:3]=S[1:4,:];A[1:4,4:5]=-L[1:4,:];b[1:4]=-inc[1:4]
    else
        A[1,1:3]=S[1,:];A[1,4:5]=-L[1,:];b[1]=-inc[1]
        A[2,1:3]=S[3,:];A[2,4:5]=-L[3,:];b[2]=-inc[3]
        A[3,1:3]=S[4,:];b[3]=-inc[4];A[4,4:5]=L[4,:]
    end
    h=hydraulic===:sealed ? 6 : 5;A[5,1:3]=S[h,:];b[5]=-inc[h]
    pivot=argmax(abs.(A[5,1:3]));hp=A[5,pivot];hp!=0 || error("Degenerate hydraulic row")
    keep=[j for j in 1:5 if j!=pivot]
    H=A[1:4,keep]-A[1:4,pivot]*transpose(A[5,keep]/hp)
    rhs=b[1:4]-A[1:4,pivot]*(b[5]/hp)
    cs=vec(maximum(abs.(H);dims=1));all(>(0),cs) || error("Degenerate mechanical column")
    E=H./transpose(cs);rr=copy(rhs)
    for iteration in 1:12
        rs=vec(maximum(abs.(E);dims=2));all(>(0),rs) || error("Degenerate mechanical row")
        E./=rs;rr./=rs;cc=vec(maximum(abs.(E);dims=1));all(>(0),cc) || error("Degenerate scaled column")
        E./=transpose(cc);cs.*=cc
    end
    condition=cond(E)
    isfinite(condition) && condition<1e14 || error("Unqualified exact-limit mechanical conditioning: n=$n,omega=$omega,condition=$condition")
    matrix_observer===nothing || matrix_observer((;matrix=A,rhs=b,traces=S,liner_basis=L,equilibrated=E,equilibrated_rhs=rr,column_scale=cs))
    x=zeros(ComplexF64,5);x[keep]=(E\rr)./cs
    x[pivot]=(b[5]-sum(A[5,keep].*x[keep]))/hp
    remainder=A*x-b;activity=abs.(A)*abs.(x)+abs.(b)
    backward=maximum(abs.(remainder)./max.(activity,eps(Float64)))
    all(isfinite,x) && isfinite(backward) || error("Nonfinite exact-limit solution")
    (;total=inc+S*x[1:3],coefficients=x,liner_state=L*x[4:5],condition,
      scaled_residual=backward,physical_remainder=remainder,physical_row_activity=activity,
      annulus=(;ann.steps,ann.row_refinement_changes),
      scope="Exact invM0,n=+/-2 exterior only; shared single-cavity trace/annulus lineage; no n0/general-source/locked-fluid-limit qualification")
end
end
