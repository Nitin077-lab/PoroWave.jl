"""
Modal primitives of the full-space Biot cavity series, the reference of the lined-cavity comparisons (check G58,
stored results). No PoroWave assembly, material or mode routine is used. Precision: the dispersion relation is solved
in BigFloat arithmetic (256 bits by default, at least 128); the wall traces (Bessel and Hankel functions), the
integration across the liner annulus and the interface system use double-precision complex arithmetic (ComplexF64).
Convention exp(-i*omega*t), relative displacement w=n*(W-u), pressure positive
in compression, total stress=lambda*div(u)*I+2G*epsilon-alpha*p*I.
"""
module BiotCavityReference
using LinearAlgebra, SpecialFunctions
export Material, dispersion, wall_radial, soil_mode_traces, Liner, annulus_basis, solve_mode, regular_incident

struct Material{T<:Real}
    G::T; lambda::T; alpha::T; invM::T; porosity::T
    rho_s::T; rho_f::T; tau::T; conductivity::T; gravity::T
end
function Material(;G,lambda,alpha,invM,porosity,rho_s,rho_f,tau,conductivity,gravity)
    values=promote(G,lambda,alpha,invM,porosity,rho_s,rho_f,tau,conductivity,gravity)
    all(isfinite,(G,lambda,alpha,porosity,rho_s,rho_f,tau,conductivity,gravity)) && G>0 && lambda+2G/3>0 && 0<porosity<1 && rho_s>0 && rho_f>0 && tau>=1 && conductivity>0 && gravity>0 && invM>=0 || error("Invalid passive Biot material")
    Material(values...)
end

function outgoing(q)
    k=sqrt(complex(q))
    imag(k)<0 && (k=-k)
    imag(k)==0 && real(k)<0 && (k=-k)
    k
end

"""
Biot dispersion directly in solid/relative variables, at arbitrary precision.
Let L=lambda+2G, rho=(1-n)rho_s+n*rho_f, D=omega^2*tau*rho_f/n+i*omega*rho_f*g/kD.
For x=k^2 the compressional polynomial, divided by M, is
 L*x^2 - [L*invM*D+alpha^2*D+omega^2*(rho-2alpha*rho_f)]*x
       + invM*(omega^2*rho*D-omega^4*rho_f^2) = 0.
The invM=0 harmonic fast branch is retained explicitly. invM=Inf is pressure
free and has one P branch with complex effective density, NOT automatically
the real-density elastic solution at finite drag.
"""
function dispersion(m::Material,omega;bits=256)
    omega>0 && isfinite(omega) || error("Positive finite frequency required")
    bits>=128 || error("Use at least128bits for the independent referee")
    setprecision(BigFloat,bits) do
        G,lambda,alpha,iM,n,rs,rf,tau,kD,g=BigFloat.((m.G,m.lambda,m.alpha,m.invM,m.porosity,m.rho_s,m.rho_f,m.tau,m.conductivity,m.gravity))
        L=lambda+2G
        w=BigFloat(omega);rho=(1-n)*rs+n*rf
        D=w^2*tau*rf/n+im*w*rf*g/kD
        gammaS=-w^2*rf/D
        xS=w^2*(rho+rf*gammaS)/G
        if isinf(iM)
            x=w^2*(rho+rf*gammaS)/L
            pmodes=[(;kind=:Pfast,k2=x,k=outgoing(x),relative_ratio=gammaS,pressure=zero(x))]
        else
            a=L;b=-(L*iM*D+alpha^2*D+w^2*(rho-2alpha*rf))
            c=iM*(w^2*rho*D-w^4*rf^2)
            disc=sqrt(b^2-4a*c)
            numerator=abs(b+disc)>=abs(b-disc) ? -(b+disc)/2 : -(b-disc)/2
            numerator==0 && error("Degenerate double compressional root needs a separate basis")
            roots=sort([numerator/a,c/numerator];by=abs)
            abs(roots[1]-roots[2])>big"1e-12"*max(abs(roots[1]),abs(roots[2])) || error("Nearly coalescing P roots require a different modal basis")
            pmodes=map(enumerate(roots)) do (j,x)
                d1=alpha*D-w^2*rf;d2=x-iM*D
                # Either row gives the same eigenvector. High precision avoids
                # subtractive cancellation; choose the safer denominator.
                gamma=abs(d1)>=abs(d2*L) ? (w^2*(rho-alpha*rf)-L*x)/d1 : (iM*w^2*rf-alpha*x)/d2
                pressure=w^2*rf+D*gamma
                (;kind=j==1 ? :Pfast : :Pslow,k2=x,k=outgoing(x),relative_ratio=gamma,pressure)
            end
        end
        smode=(;kind=:S,k2=xS,k=outgoing(xS),relative_ratio=gammaS,pressure=zero(xS))
        (;P=pmodes,S=smode,rho,D,omega=w,precision_bits=bits)
    end
end

"Wall f,f',f'' of outgoing cylindrical potential with f(R)=1."
function wall_radial(n::Integer,k,R::Real)
    R>0 || error("Positive radius required")
    m=abs(n);z=ComplexF64(k)*R
    if z==0
        m==0 && error("Incompressible n=0 requires a separately specified pressure gauge/limit")
        return (1.0+0im,-m/R+0im,m*(m+1)/R^2+0im)
    end
    # exp(-i*z) scaling removes large slow-wave exponential attenuation.
    # Ratio recurrence avoids high-order H_m overflow for small |z|.
    ratio=besselhx(1,1,z)/besselhx(0,1,z)
    for j in 1:m
        ratio=2j/z-inv(ratio)
    end
    f1=m/R-ComplexF64(k)*ratio
    f2=-f1/R-(ComplexF64(k)^2-m^2/R^2)
    all(isfinite,(real(f1),imag(f1),real(f2),imag(f2))) || error("Nonfinite Hankel trace")
    (1.0+0im,f1,f2)
end

"Regular cylindrical potential normalized to one at R, for compatible incident modes."
function regular_radial(n::Integer,k,R::Real)
    R>0 || error("Positive radius required")
    order=abs(n);z=ComplexF64(k)*R
    z==0 && return (1.0+0im,order/R+0im,order*(order-1)/R^2+0im)
    f=besseljx(order,z)
    abs(f)>floatmin(Float64) || error("Regular modal normalization is singular near a Bessel zero")
    # Common exp(-abs(Im(z))) scaling cancels in these derivative ratios.
    f1=ComplexF64(k)*(besseljx(order-1,z)-besseljx(order+1,z))/(2*f)
    f2=ComplexF64(k)^2*(besseljx(order-2,z)-2*f+besseljx(order+2,z))/(4*f)
    all(isfinite,(f1,f2)) || error("Nonfinite regular modal derivative")
    (1.0+0im,f1,f2)
end

"""Soil modal columns, arbitrary signed n. Rows ur,ut,srr,srt,p,wr,stt,wt.
The radial normal is +e_r on BOTH sides of the future interface equations.
"""
function soil_mode_traces(m::Material,omega,n::Integer,R;bits=256,radial=wall_radial)
    modes=dispersion(m,omega;bits);columns=Vector{ComplexF64}[]
    for mode in modes.P
        f,f1,f2=radial(n,mode.k,R)
        x=ComplexF64(mode.k2);gamma=ComplexF64(mode.relative_ratio);p=ComplexF64(mode.pressure)
        ur=f1;ut=im*n*f/R
        srr=-m.lambda*x*f+2m.G*f2-m.alpha*p*f
        srt=2m.G*im*n*(f1/R-f/R^2)
        stt=-m.lambda*x*f+2m.G*(f1/R-n^2*f/R^2)-m.alpha*p*f
        push!(columns,[ur,ut,srr,srt,p*f,gamma*ur,stt,gamma*ut])
    end
    f,f1,f2=radial(n,modes.S.k,R);gamma=ComplexF64(modes.S.relative_ratio)
    ur=im*n*f/R;ut=-f1;srr=2m.G*im*n*(f1/R-f/R^2)
    srt=m.G*(-f2+f1/R-n^2*f/R^2)
    push!(columns,[ur,ut,srr,srt,0im,gamma*ur,-srr,gamma*ut])
    hcat(columns...)
end

"Compatible regular incident amplitudes ordered fast P, slow P, S; potential values at R."
function regular_incident(m::Material,omega,n::Integer,R,amplitudes)
    isfinite(m.invM) && m.invM>0 || error("Regular driver currently requires finite positive invM")
    length(amplitudes)==3 && all(isfinite,amplitudes) || error("Three finite modal amplitudes required")
    soil_mode_traces(m,omega,n,R;radial=regular_radial)*amplitudes
end

struct Liner
    G::Float64
    lambda::Float64
    rho::Float64
    inner_radius::Float64
end
function Liner(;G,lambda,rho,inner_radius)
    all(isfinite,(G,lambda,rho,inner_radius)) && G>0 && lambda+2G/3>0 && rho>=0 && inner_radius>0 || error("Invalid elastic annulus")
    Liner(G,lambda,rho,inner_radius)
end

# Independent radial balance, not a PoroWave element or transfer helper.
# x=r/R; y=[ur,ut,R*srr/G,R*srt/G,N/G,M/(G*R)]. All rows have
# displacement units. Integral signs: N=int sigma_tt dr,
# M=int sigma_tt*(r-mid_radius) dr, tensile hoop stress positive.
function liner_rhs(y,x,n,c,inertia,mid)
    ur,ut,tr,tt=(y[j,:] for j in 1:4)
    dur=(tr-c*(ur+im*n*ut)/x)/(c+2)
    dut=tt+(ut-im*n*ur)/x
    hoop=c*dur+(c+2)*(ur+im*n*ut)/x
    dtr=-inertia*ur-(tr-hoop+im*n*tt)/x
    dtt=-inertia*ut-(2tt+im*n*hoop)/x
    permutedims(hcat(dur,dut,dtr,dtt,hoop,hoop*(x-mid)))
end
function propagate_annulus(l::Liner,omega,n,R,steps)
    x0=l.inner_radius/R;dx=(1-x0)/steps;mid=(1+x0)/2
    y=zeros(ComplexF64,6,2);y[1,1]=1;y[2,2]=1
    c=l.lambda/l.G;inertia=l.rho*omega^2*R^2/l.G
    for j in 0:steps-1
        x=x0+j*dx
        a=liner_rhs(y,x,n,c,inertia,mid)
        b=liner_rhs(y+dx/2*a,x+dx/2,n,c,inertia,mid)
        cc=liner_rhs(y+dx/2*b,x+dx/2,n,c,inertia,mid)
        d=liner_rhs(y+dx*cc,x+dx,n,c,inertia,mid)
        y+=dx/6*(a+2b+2cc+d)
    end
    y
end

"""Two inner-traction-free dynamic elastic-annulus columns.
Independent radial-state RK4 with step doubling; the reported change is a
numerical refinement measure, not a rigorous error bound. No impedance inverse
or static rigid-mode shortcut. A singular/resonant boundary solve remains visible.
"""
function annulus_basis(l::Liner,omega,n::Integer,R;tol=2e-12,maxsteps=16384)
    isfinite(omega) && omega>=0 && isfinite(R) && R>l.inner_radius || error("Invalid annulus geometry/frequency")
    isfinite(tol) && tol>0 || error("Positive refinement tolerance required")
    steps=16;coarse=propagate_annulus(l,omega,n,R,steps)
    change=Inf
    while steps*2<=maxsteps
        steps*=2;fine=propagate_annulus(l,omega,n,R,steps)
        change=norm(fine-coarse)/max(norm(fine),eps(Float64))
        all(isfinite,fine) || error("Nonfinite annulus propagation")
        # Check thrust and moment rows individually. The tiny absolute floor is
        # stated in displacement units after nondimensionalization; it only
        # regularizes components at numerical zero, not finite-force errors.
        natural=norm(fine[1:2,:])
        row_changes=[norm(fine[j,:]-coarse[j,:])/max(norm(fine[j,:]),1e-12*natural) for j in 1:6]
        if maximum(row_changes)<=tol
            physical=copy(fine);physical[3:4,:]*=l.G/R
            physical[5,:]*=l.G;physical[6,:]*=l.G*R
            return (;basis=physical,steps,refinement_change=change,row_refinement_changes=row_changes)
        end
        coarse=fine
    end
    error("Annulus integration did not meet refinement tolerance: $change at $steps steps")
end

"""Hydraulic wall row in trace space (ur,ut,srr,srt,p,wr,stt,wt): impermeable wr=0, free-draining p=0, or the
leaky (Robin) lining  -i*omega*(w.n_out) = kappa*p  with n_out=-e_r (flow out of the ground for p>0, compression
positive), kappa=leakance/(rho_f*g), leakance=k_l/t_l [1/s]:  i*omega*wr - kappa*p = 0. The leaky row is
normalised by (omega + kappa*G/R) so that it tends to i*wr (Lambda->0) and -(R/G)*p (Lambda->Inf) times a unit factor.
"""
function hydraulic_row(m::Material,omega,R,hydraulic,leakance)
    row=zeros(ComplexF64,8)
    if hydraulic==:sealed
        row[6]=1
    elseif hydraulic==:draining
        row[5]=1
    else
        kappa=leakance/(m.rho_f*m.gravity);scale=omega+kappa*m.G/R
        row[6]=im*omega/scale;row[5]=-kappa/scale
    end
    row
end

"""Solve one full-space cavity mode for supplied compatible incident traces.
Trace order: ur,ut,total srr,total srt,p,relative wr,total stt,relative wt.
Caller MUST supply a compatible incident harmonic Biot field and its provenance;
this interface cannot infer that compatibility from a single boundary circle.
For finite positive invM, three soil waves are retained. Exact invM=0/Inf
singular boundary limits require separate limit bases and are rejected here.
"""
function solve_mode(m::Material,omega,n::Integer,R,incident;
                    liner=nothing,interface=:bonded,hydraulic=:sealed,leakance=nothing,
                    annulus_tol=2e-12,matrix_observer=nothing)
    isfinite(m.invM) && m.invM>0 || error("Use finite positive invM until singular boundary limits are qualified")
    length(incident)==8 && all(isfinite,incident) || error("Eight finite incident traces required")
    interface in (:bonded,:slip) || error("Interface must be bonded or slip")
    hydraulic in (:sealed,:draining,:leaky) || error("Hydraulic wall must be sealed, draining or leaky")
    (hydraulic==:leaky)==(leakance!==nothing) || error("leakance (k_l/t_l) is required for, and only for, the leaky wall")
    hydraulic==:leaky && !(leakance isa Real && isfinite(leakance) && leakance>0) && error("Leakance must be finite and positive")
    S=soil_mode_traces(m,omega,n,R);inc=ComplexF64.(incident)
    hrow=transpose(hydraulic_row(m,omega,R,hydraulic,leakance))
    # Exact selection rows for the two historical limits keep their arithmetic unchanged.
    h=hydraulic==:sealed ? 6 : 5
    Sh=hydraulic==:leaky ? hrow*S : S[h:h,:]
    ih=hydraulic==:leaky ? (hrow*inc)[1] : inc[h]
    ann=liner===nothing ? nothing : annulus_basis(liner,omega,n,R;tol=annulus_tol)
    if liner===nothing
        A=vcat(S[[3,4],:],Sh);b=vcat(-inc[[3,4]],-ih)
    else
        L=ann.basis
        A=zeros(ComplexF64,5,5);b=zeros(ComplexF64,5)
        if interface==:bonded
            A[1:4,1:3]=S[1:4,:];A[1:4,4:5]=-L[1:4,:];b[1:4]=-inc[1:4]
        else
            A[1,1:3]=S[1,:];A[1,4:5]=-L[1,:];b[1]=-inc[1]
            A[2,1:3]=S[3,:];A[2,4:5]=-L[3,:];b[2]=-inc[3]
            A[3,1:3]=S[4,:];b[3]=-inc[4]
            if n==0 && liner.rho==0
                # Massless axisymmetric slip liner has an arbitrary rigid
                # rotation. Fix its inner tangential displacement to zero;
                # the omitted shear equation is identically zero by symmetry.
                A[4,5]=1
            else
                A[4,4:5]=L[4,:]
            end
        end
        A[5,1:3]=vec(Sh);b[5]=-ih
    end
    # Exact hydraulic Schur complement. A unit-solid-potential slow wave
    # has huge relative-fluid amplitude as drag grows. Row/column scaling
    # alone cannot remove that representation imbalance. Eliminate ONE
    # coefficient using the hydraulic equation, retain and recover it below.
    pivot=argmax(abs.(A[end,1:3]));hydraulic_pivot=A[end,pivot]
    hydraulic_pivot!=0 || error("Degenerate hydraulic modal row")
    keep=[j for j in axes(A,2) if j!=pivot]
    reduced=A[1:end-1,keep]-A[1:end-1,pivot]*transpose(A[end,keep]/hydraulic_pivot)
    reduced_rhs=b[1:end-1]-A[1:end-1,pivot]*(b[end]/hydraulic_pivot)
    # Balance columns first, then alternate row/column scaling. No boundary
    # equation or physical coefficient is changed by these transformations.
    col_scale=vec(maximum(abs.(reduced);dims=1))
    all(>(0),col_scale) || error("Degenerate reduced modal column")
    Ae=reduced./transpose(col_scale);br=copy(reduced_rhs)
    for iteration in 1:12
        row_scale=vec(maximum(abs.(Ae);dims=2))
        all(>(0),row_scale) || error("Degenerate interface equation")
        Ae./=row_scale;br./=row_scale
        cs=vec(maximum(abs.(Ae);dims=1))
        all(>(0),cs) || error("Degenerate modal column")
        Ae./=transpose(cs);col_scale.*=cs
    end
    condition=cond(Ae)
    matrix_observer===nothing || matrix_observer((;matrix=A,equilibrated=Ae,rhs=b,equilibrated_rhs=br,column_scale=col_scale,condition))
    isfinite(condition) && condition<1e14 || error("Unqualified ill-conditioned reduced interface system: n=$n, kD=$(m.conductivity), alpha=$(m.alpha), interface=$interface, hydraulic=$hydraulic, condition=$condition")
    coefficients=zeros(ComplexF64,size(A,2))
    coefficients[keep]=(Ae\br)./col_scale
    coefficients[pivot]=(b[end]-sum(A[end,keep].*coefficients[keep]))/hydraulic_pivot
    total=inc+S*coefficients[1:3]
    physical_remainder=A*coefficients-b
    residual=norm(physical_remainder)/max(norm(A)*norm(coefficients)+norm(b),eps(Float64))
    row_activity=abs.(A)*abs.(coefficients)+abs.(b)
    scaled_residual=maximum(abs.(physical_remainder)./max.(row_activity,eps(Float64)))
    liner_state=liner===nothing ? nothing : ann.basis*coefficients[4:5]
    (;total,coefficients,liner_state,condition,residual,scaled_residual,
      condition_scope="equilibrated mechanical Schur complement; hydraulic coefficient recovered",
      annulus=ann===nothing ? nothing : (;ann.steps,ann.refinement_change,ann.row_refinement_changes))
end
end
