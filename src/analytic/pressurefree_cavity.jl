"""
Separate M=0 pressure-free, draining-only cavity model (G52 scoped work).
exp(-i omega t), w=n(W-u), total stress is the drained elastic skeleton stress.
At finite drag rho_eff=rho-omega^2*rho_f^2/D is complex. This is NOT the
ordinary real-density drained elastic model, nor an M=Inf undrained model.
Original Biot singular-limit guards are unchanged. No FE assembly is imported.
"""
module PressureFreeCavityReference
using LinearAlgebra
include("biot_cavity.jl")
include("cylindrical_big.jl")
const B=BiotCavityReference
const C=CylindricalBig
export Material,Liner,modes,traces,regular_incident,solve_mode
const Material=B.Material
const Liner=B.Liner

function guard(m,omega;hydraulic=:draining)
    isinf(m.invM) && m.invM>0 || error("This separate model requires exactly invM=+Inf (M=0)")
    isfinite(omega) && omega>0 || error("Exact static and nonpositive frequencies are unsupported")
    hydraulic==:draining || error("Sealed M=0 needs a separate boundary-layer limiting problem")
end
function modes(m,omega;bits=256)
    guard(m,omega)
    128<=bits<=2048 || error("Supported precision is128..2048bits")
    setprecision(BigFloat,bits) do
        G,lam,n,rs,rf,tau,kD,g=BigFloat.((m.G,m.lambda,m.porosity,m.rho_s,m.rho_f,m.tau,m.conductivity,m.gravity))
        om=BigFloat(omega);rho=(1-n)*rs+n*rf
        D=om^2*tau*rf/n+im*om*rf*g/kD
        gamma=-om^2*rf/D;effective_density=rho+rf*gamma
        kp=B.outgoing(om^2*effective_density/(lam+2G));ks=B.outgoing(om^2*effective_density/G)
        (;kp,ks,gamma,effective_density,rho,D,bits)
    end
end

# Independent regular Jn series after cancelling its common (z/2)^n/n! factor.
# This avoids subtracting nearly proportional small-k P/S columns in Float64.
function regular_wall(n,k,R;bits=256)
    setprecision(BigFloat,bits+96) do
        r=BigFloat(R);m=abs(n);z=k*r
        abs(z)<=64 || error("Regular pressure-free series supports |kR|<=64 only")
        t=one(z);s=t;s1=zero(z);s2=zero(z)
        for j in 1:10000
            t*=(-z*z/4)/(BigFloat(j)*(m+j));s+=t;s1+=j*t;s2+=j*j*t
            ratio=abs(z*z/4)/(BigFloat(j+1)*(m+j+1))
            if ratio<big"0.5" && abs(t)*(j+1)^2/max(abs(s),eps(BigFloat))<ldexp(BigFloat(1),-bits-24)
                abs(s)>ldexp(BigFloat(1),-(bits÷2)) || error("Near a regular Bessel normalization zero")
                return (one(z),(m+2s1/s)/r,(m*(m-1)+(4s2+(4m-2)*s1)/s)/r^2)
            end
        end
        error("Regular pressure-free series did not converge")
    end
end

function traces(m,omega,n::Integer,R;regular=false,bits=256)
    guard(m,omega);isfinite(R) && R>0 || error("Positive finite radius required")
    d=modes(m,omega;bits)
    setprecision(BigFloat,bits+96) do
        radial=k->regular ? regular_wall(n,k,R;bits) : C.wall_radial_big(n,k,R;bits)
        G,lam,r=BigFloat.((m.G,m.lambda,R));nn=BigFloat(n)
        f,fp,fpp=radial(d.kp)
        ur=fp;ut=im*nn*f/r
        P=[ur,ut,2G*fpp-lam*d.kp^2*f,2G*im*nn*(fp/r-f/r^2),zero(f),d.gamma*ur,
           2G*(fp/r-nn^2*f/r^2)-lam*d.kp^2*f,d.gamma*ut]
        f,fp,fpp=radial(d.ks)
        ur=im*nn*f/r;ut=-fp;srr=2G*im*nn*(fp/r-f/r^2)
        S=[ur,ut,srr,G*(-fpp+fp/r-nn^2*f/r^2),zero(f),d.gamma*ur,-srr,d.gamma*ut]
        hcat(P,S)
    end
end
function regular_incident(m,omega,n,R,amplitudes;bits=256)
    length(amplitudes)==2 && all(isfinite,amplitudes) || error("Two finite P/S potential amplitudes required")
    traces(m,omega,n,R;regular=true,bits)*Complex{BigFloat}.(amplitudes)
end

function solve_mode(m,omega,n::Integer,R,incident;liner=nothing,interface=:bonded,
                    hydraulic=:draining,bits=256,annulus_tol=2e-12)
    guard(m,omega;hydraulic)
    interface in (:bonded,:slip) || error("Only bonded/slip interfaces supported")
    length(incident)==8 && all(isfinite,incident) || error("Eight finite compatible incident traces required")
    incident[5]==0 || error("Pressure-free incident pressure must be exactly zero")
    setprecision(BigFloat,bits+96) do
        S=traces(m,omega,n,R;bits);inc=Complex{BigFloat}.(incident)
        d=modes(m,omega;bits)
        norm(inc[6:2:8]-d.gamma*inc[1:2])/max(norm(inc[1:2]),eps(BigFloat))<big"1e-50" || error("Incident relative displacement is incompatible with the pressure-free model")
        ann=liner===nothing ? nothing : B.annulus_basis(liner,omega,n,R;tol=annulus_tol)
        if liner===nothing
            A=S[3:4,:];rhs=-inc[3:4]
        else
            L=Complex{BigFloat}.(ann.basis)
            A=zeros(Complex{BigFloat},4,4);rhs=zeros(Complex{BigFloat},4)
            if interface==:bonded
                A[:,1:2]=S[1:4,:];A[:,3:4]=-L[1:4,:];rhs=-inc[1:4]
            else
                A[1,1:2]=S[1,:];A[1,3:4]=-L[1,:];rhs[1]=-inc[1]
                A[2,1:2]=S[3,:];A[2,3:4]=-L[3,:];rhs[2]=-inc[3]
                A[3,1:2]=S[4,:];rhs[3]=-inc[4]
                if n==0 && liner.rho==0
                    A[4,4]=1 # massless axisymmetric slip rotation gauge only
                else
                    A[4,3:4]=L[4,:]
                end
            end
        end
        cs=vec(maximum(abs.(A);dims=1));all(>(0),cs) || error("Degenerate modal column")
        E=A./transpose(cs);rs=vec(maximum(abs.(E);dims=2));all(>(0),rs) || error("Degenerate interface row")
        E./=rs;rr=rhs./rs
        condition=cond(ComplexF64.(E))
        isfinite(condition) && condition<1e14 || error("Unqualified pressure-free interface conditioning: $condition")
        coeff=(E\rr)./cs;total=inc+S*coeff[1:2]
        defect=A*coeff-rhs;activity=abs.(A)*abs.(coeff)+abs.(rhs)
        backward=maximum(abs.(defect)./max.(activity,eps(BigFloat)))
        state=ann===nothing ? nothing : Complex{BigFloat}.(ann.basis)*coeff[3:4]
        (;total,coefficients=coeff,liner_state=state,backward,condition,effective_density=d.effective_density,
          gamma=d.gamma,bits,annulus=ann===nothing ? nothing : (;ann.steps,ann.row_refinement_changes),
          scope="M=0 draining-only complex-density elasticity; no sealed/static/ideal-undrained limit acceptance")
    end
end
end
