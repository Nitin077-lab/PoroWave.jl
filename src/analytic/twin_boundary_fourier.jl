"""Second implementation of the coupling between two lined openings (reference of check G61, stored results).

The Graf-addition implementation is not used. Cross-opening waves are evaluated
directly at physical points, rotated to the target frame, then Fourier projected.
The Biot dispersion, the single-opening wall traces and the liner ODE are those of
biot_cavity.jl, shared with the single-opening series.
Convention exp(in*theta-i*omega*t); soil stress is TOTAL, w=n*(W-u).
"""
module TwinBoundaryFourier
using LinearAlgebra,SpecialFunctions,JSON3
include("biot_cavity.jl")
const B=BiotCavityReference
export response,plane_fast_incident,B

function parameters(m,omega)
    isfinite(m.invM) && m.invM>0 || error("Finite positive invM only")
    d=B.dispersion(m,omega)
    waves=[(;k=ComplexF64(q.k),k2=ComplexF64(q.k2),gamma=ComplexF64(q.relative_ratio),
             pressure=ComplexF64(q.pressure),kind=:P) for q in d.P]
    push!(waves,(;k=ComplexF64(d.S.k),k2=ComplexF64(d.S.k2),gamma=ComplexF64(d.S.relative_ratio),pressure=0im,kind=:S))
    length(waves)==3 || error("Three finite-compressibility waves required")
    waves
end

"Unit fast-P potential at global x=0, traveling along+x. No amplitude fit."
function plane_fast_incident(m,omega)
    wave=first(parameters(m,omega));k=wave.k
    sample(x,y)=begin
        f=exp(im*k*x);u=ComplexF64[im*k*f,0];w=wave.gamma*u
        stress=ComplexF64[-(m.lambda+2m.G)*wave.k2*f-m.alpha*wave.pressure*f,
                          -m.lambda*wave.k2*f-m.alpha*wave.pressure*f,0]
        (;u,w,stress,p=wave.pressure*f,potential=f)
    end
    sigma0=abs((m.lambda+2m.G)*wave.k2+m.alpha*wave.pressure)
    isfinite(sigma0) && sigma0>0 || error("Nonzero incident stress normalization required")
    (;sample,sigma0,wave,normalization="Unit fastP potential at global x=0; exp(ik*x-iwt)")
end

"Physical Cartesian field -> target polar trace, +er on both interface sides."
function polar_trace(v,theta)
    c,s=cos(theta),sin(theta);xx,yy,xy=v.stress
    ComplexF64[c*v.u[1]+s*v.u[2],-s*v.u[1]+c*v.u[2],
       c*c*xx+s*s*yy+2c*s*xy,(yy-xx)*c*s+(c*c-s*s)*xy,v.p,
       c*v.w[1]+s*v.w[2],s*s*xx+c*c*yy-2c*s*xy,-s*v.w[1]+c*v.w[2]]
end

"Local source polar frame -> target polar frame, no vector/stress phase fit."
function rotate_trace(a,delta)
    c,s=cos(delta),sin(delta);ur,ut,rr,rt,p,wr,tt,wt=a
    ComplexF64[c*ur-s*ut,s*ur+c*ut,c*c*rr+s*s*tt-2c*s*rt,
       c*s*(rr-tt)+(c*c-s*s)*rt,p,c*wr-s*wt,
       s*s*rr+c*c*tt+2c*s*rt,s*wr+c*wt]
end

"Potential H_|n|(kr)/H_|n|(kR), stable scaled evaluation; no Graf addition."
function outgoing_radial(n,wave,r,R,denominator)
    r>=R*(1-16eps(Float64)) || error("Outgoing source evaluated inside its opening")
    k=wave.k;a=abs(n);z=k*r
    phase=exp(im*k*(r-R))
    f=besselhx(a,1,z)/denominator*phase
    f1=a/r*f-k*besselhx(a+1,1,z)/denominator*phase
    f2=-f1/r-(wave.k2-a*a/r^2)*f
    all(isfinite,(f,f1,f2)) || error("Unqualified Hankel overflow/cancellation")
    f,f1,f2
end

function outgoing_trace(m,wave,n,r,R,denominator)
    f,f1,f2=outgoing_radial(n,wave,r,R,denominator)
    if wave.kind===:P
        ur=f1;ut=im*n*f/r
        rr=-m.lambda*wave.k2*f+2m.G*f2-m.alpha*wave.pressure*f
        rt=2m.G*im*n*(f1/r-f/r^2)
        tt=-m.lambda*wave.k2*f+2m.G*(f1/r-n*n*f/r^2)-m.alpha*wave.pressure*f
        return ComplexF64[ur,ut,rr,rt,wave.pressure*f,wave.gamma*ur,tt,wave.gamma*ut]
    end
    ur=im*n*f/r;ut=-f1;rr=2m.G*im*n*(f1/r-f/r^2)
    rt=m.G*(-f2+f1/r-n*n*f/r^2)
    ComplexF64[ur,ut,rr,rt,0im,wave.gamma*ur,-rr,wave.gamma*ut]
end

function soil_bc(a,interface,hydraulic)
    h=hydraulic===:sealed ? 6 : 5
    interface===:bonded ? a[[1,2,3,4,h]] : ComplexF64[a[1],a[3],a[4],0,a[h]]
end
function liner_bc(L,interface)
    interface===:bonded && return -L[1:4,:]
    a=zeros(ComplexF64,4,size(L,2));a[1,:]=-L[1,:];a[2,:]=-L[3,:];a[4,:]=L[4,:];a
end

function equilibrated_solve(A,b)
    C=vec(maximum(abs.(A);dims=1));all(>(0),C) || error("Zero global column")
    E=A./transpose(C);rhs=copy(b);D=ones(size(A,1))
    for iteration in 1:12
        r=vec(maximum(abs.(E);dims=2));all(>(0),r) || error("Zero global boundary equation")
        E./=r;rhs./=r;D./=r
        c=vec(maximum(abs.(E);dims=1));all(>(0),c) || error("Zero equilibrated column")
        E./=transpose(c);C.*=c
    end
    condition=cond(E)
    isfinite(condition) && condition<1e14 || error("Unqualified global interface conditioning: $condition")
    # An exact scalar constraint can prescribe exact zero. Dense QR
    # can contaminate that coefficient with a tiny value whose componentwise
    # backward residual is nevertheless one. Factor exact isolated components
    # by substitution, preserving even tiny NONZERO rhs values. Never sparsify by a
    # tolerance or remove a Fourier mode. Check every original equation below.
    isolated=NamedTuple[]
    for i in axes(A,1)
        columns=findall(!iszero,view(A,i,:))
        length(columns)==1 || continue
        j=only(columns)
        push!(isolated,(;row=i,column=j,value=b[i]/A[i,j],pivot=A[i,j],rhs=b[i]))
    end
    known_rows=Int[v.row for v in isolated];known_columns=Int[v.column for v in isolated]
    length(unique(known_columns))==length(known_columns) || error("Dependent singleton equations; singular boundary system")
    active_rows=setdiff(collect(axes(A,1)),known_rows)
    active_columns=setdiff(collect(axes(A,2)),known_columns)
    isempty(active_rows) && error("Unsupported wholly isolated boundary system")
    factor=qr(E[active_rows,active_columns]);x=zeros(ComplexF64,size(A,2))
    for v in isolated;x[v.column]=v.value;end
    reduced_rhs=rhs[active_rows]-E[active_rows,known_columns]*(C[known_columns].*x[known_columns])
    x[active_columns]=(factor\reduced_rhs)./C[active_columns]
    function check(solution)
        residual=A*solution-b;activity=abs.(A)*abs.(solution)+abs.(b)
        all(activity[j]>0 || residual[j]==0 for j in eachindex(activity)) || error("Residual on zero-activity equation")
        rows=[activity[j]==0 ? 0. : abs(residual[j])/activity[j] for j in eachindex(activity)]
        whole=norm(residual)/(norm(A)*norm(solution)+norm(b))
        (;residual,activity,rows,whole)
    end
    initial_x=copy(x)
    initial=check(x)
    history=[(;iteration=0,maximum_componentwise=maximum(initial.rows),whole=initial.whole)]
    if max(maximum(initial.rows),initial.whole)>=1e-10
        Ab,bb=setprecision(BigFloat,256) do
            Complex{BigFloat}.(A),Complex{BigFloat}.(b)
        end
        for iteration in 1:6
            remainder=setprecision(BigFloat,256) do
                ComplexF64.(bb-Ab*Complex{BigFloat}.(x))
            end
            x[active_columns].+=(factor\(D[active_rows].*remainder[active_rows]))./C[active_columns]
            current=check(x)
            push!(history,(;iteration,maximum_componentwise=maximum(current.rows),whole=current.whole))
            max(maximum(current.rows),current.whole)<1e-10 && break
        end
    end
    residual=A*x-b;activity=abs.(A)*abs.(x)+abs.(b)
    # A zero-activity row is identically zero and must have an exact-zero residual.
    all(activity[j]>0 || residual[j]==0 for j in eachindex(activity)) || error("Residual on zero-activity equation")
    rows=[activity[j]==0 ? 0. : abs(residual[j])/activity[j] for j in eachindex(activity)]
    whole=norm(residual)/(norm(A)*norm(x)+norm(b))
    if !(maximum(rows)<1e-10 && whole<1e-10)
        if get(ENV,"POROWAVE_G61_DUMP_FAILED_ALGEBRA","")=="1"
            path=joinpath(ENV["POROWAVE_RESULTS"],"g61_failed_algebra.json")
            isfile(path) && error("Never overwrite failed algebra evidence")
            payload=(;condition,maximum_componentwise_residual=maximum(rows),whole,
                row_residuals=rows,residual,activity,x,initial_x,b,column_scaling=C,
                row_scaling=D,refinement_history=history,isolated_components=isolated,
                A_rows=[collect(A[i,:]) for i in axes(A,1)],
                scaled_rows=[collect(E[i,:]) for i in axes(E,1)],scaled_rhs=rhs,
                scope="Unchanged original matrix/rhs with initial and final solutions and arithmetic-refinement history; unchanged1e-10 componentwise and whole residual criteria")
            open(path*".partial","w") do io;JSON3.write(io,payload);end
            Base.Filesystem.rename(path*".partial",path)
        end
        error("Global algebraic residual exceeds declared bound: componentwise=$(maximum(rows)), whole=$whole, cond=$condition")
    end
    (;x,condition,row_residuals=rows,whole_residual=whole,refinement_history=history,isolated_components=isolated,
        solve_scope="Exact singleton constraint substitution and equilibrated denseQR remainder, at most six256-bit residual corrections against unchanged original matrix/rhs; unchanged full-system no-floor guard")
end

function point_fields(m,omega,R,centers,liner,orders,waves,denoms,coeffs,target,theta,incident,annuli)
    nc=length(centers);no=length(orders);soil=polar_trace(incident.sample(centers[target][1]+R*cos(theta),centers[target][2]+R*sin(theta)),theta)
    components=[copy(soil)];lin=zeros(ComplexF64,6);inner=zeros(ComplexF64,2)
    liner_components=Vector{ComplexF64}[]
    for src in 1:nc
        val=zeros(ComplexF64,8)
        dx=centers[target][1]+R*cos(theta)-centers[src][1]
        dy=centers[target][2]+R*sin(theta)-centers[src][2]
        r=src==target ? R : hypot(dx,dy);phi=src==target ? theta : atan(dy,dx)
        for (jn,n) in enumerate(orders),q in 1:3
            t=outgoing_trace(m,waves[q],n,r,R,denoms[q,jn])*cis(n*phi)
            src==target || (t=rotate_trace(t,phi-theta))
            val+=t*coeffs[(src-1)*5no+(jn-1)*5+q]
        end
        soil+=val;push!(components,val)
    end
    for (jn,n) in enumerate(orders)
        c=coeffs[(target-1)*5no+(jn-1)*5+4:(target-1)*5no+(jn-1)*5+5]
        # Keep the two inner-displacement basis terms separate for residual
        # activity. Slip shear traction vanishes by their cancellation; using
        # only the already summed liner traction as its denominator would
        # produce a meaningless relative residual near one at numerical zero.
        for j in 1:2
            contribution=annuli[jn].basis[:,j]*c[j]*cis(n*theta)
            push!(liner_components,contribution);lin+=contribution
        end
        inner+=c*cis(n*theta)
    end
    (;soil,liner_state=lin,inner,soil_components=components,liner_components)
end

"""Global finite-mode interface solve, identical circles in homogeneous full space.
No half-space/surface/PML/FE model is implied. Returned residuals are for the
actual projected/collocation operator; off-grid and truncation checks remain.
"""
function response(m,omega,R,centers;liner,interface=:bonded,hydraulic=:sealed,nmax=16,nsample=256,ncheck=720)
    0<nmax<=48 && nsample>=8nmax && ncheck>=8nmax || error("Bounded nmax<=48 and oversampled projection/check grids required")
    interface in (:bonded,:slip) && hydraulic in (:sealed,:draining) || error("Unsupported boundary condition")
    length(centers) in (1,2) || error("This qualification is one/two identical circles only")
    all(length(c)==2 && all(isfinite,c) for c in centers) || error("Finite 2D centers required")
    for i in eachindex(centers),j in i+1:length(centers)
        hypot((centers[i].-centers[j])...)>2R || error("Nonoverlapping separate circles required")
    end
    R>liner.inner_radius>0 && liner.rho>0 || error("Positive-density finite elastic lining required")
    waves=parameters(m,omega);incident=plane_fast_incident(m,omega)
    orders=collect(-nmax:nmax);no=length(orders);nc=length(centers);ndof=nc*5no
    theta=collect(0:nsample-1).*(2pi/nsample);F=ComplexF64[cis(-n*t)/nsample for n in orders,t in theta]
    denoms=ComplexF64[besselhx(abs(n),1,w.k*R) for w in waves,n in orders]
    all(z->isfinite(z)&&z!=0,denoms) || error("Unsupported outgoing normalization")
    trace_checks=Float64[]
    for (j,n) in enumerate(orders)
        shared=B.soil_mode_traces(m,omega,n,R)
        for q in 1:3
            direct=outgoing_trace(m,waves[q],n,R,R,denoms[q,j])
            # Unit mismatch cannot hide in mixed displacement/stress norms:
            # compare each row using fixed whole-modal-column row activity.
            # At self wall there is no angular/frame transformation.
            scale=max.(abs.(shared[:,q]),abs.(direct))
            err=[scale[i]==0 ? (direct[i]==shared[i,q] ? 0. : Inf) : abs(direct[i]-shared[i,q])/scale[i] for i in 1:8]
            push!(trace_checks,maximum(err))
            maximum(err)<1e-10 || error("Direct/self-wall formula failure: n=$n wave=$q row_ratios=$err direct=$direct shared=$(shared[:,q])")
        end
    end
    maximum(trace_checks)<1e-10 || error("Direct point-trace/self-wall formula consistency failed")
    annuli=[B.annulus_basis(liner,omega,n,R;tol=2e-12) for n in orders]
    A=zeros(ComplexF64,ndof,ndof);rhs=zeros(ComplexF64,ndof)
    ix(t,j,q)=(t-1)*5no+(j-1)*5+q
    for target in 1:nc
        inc=hcat([soil_bc(polar_trace(incident.sample(centers[target][1]+R*cos(t),centers[target][2]+R*sin(t)),t),interface,hydraulic) for t in theta]...)
        projected=inc*transpose(F)
        for (j,n) in enumerate(orders)
            ir=ix(target,j,1):ix(target,j,5);rhs[ir]=-projected[:,j]
            S=B.soil_mode_traces(m,omega,n,R)
            A[ir,ix(target,j,1):ix(target,j,3)]=hcat([soil_bc(S[:,q],interface,hydraulic) for q in 1:3]...)
            A[ix(target,j,1):ix(target,j,4),ix(target,j,4):ix(target,j,5)]=liner_bc(annuli[j].basis,interface)
        end
        for src in 1:nc
            src==target && continue
            for (j,n) in enumerate(orders),q in 1:3
                V=zeros(ComplexF64,5,nsample)
                for (k,t) in enumerate(theta)
                    dx=centers[target][1]+R*cos(t)-centers[src][1];dy=centers[target][2]+R*sin(t)-centers[src][2]
                    r=hypot(dx,dy);phi=atan(dy,dx)
                    trace=outgoing_trace(m,waves[q],n,r,R,denoms[q,j])*cis(n*phi)
                    V[:,k]=soil_bc(rotate_trace(trace,phi-t),interface,hydraulic)
                end
                P=V*transpose(F)
                for jn in eachindex(orders)
                    A[ix(target,jn,1):ix(target,jn,5),ix(src,j,q)]=P[:,jn]
                end
            end
        end
    end
    solve=equilibrated_solve(A,rhs);checktheta=collect(0:ncheck-1).*(2pi/ncheck)
    curves=[];physical=[];per_mode=[]
    hoopfactor=4liner.G*(liner.lambda+liner.G)/(liner.lambda+2liner.G)
    for target in 1:nc
        hoop=zeros(ComplexF64,ncheck);p=similar(hoop);N=similar(hoop);M=similar(hoop)
        residues=zeros(ComplexF64,5,ncheck);activities=zeros(Float64,5,ncheck)
        for (j,t) in enumerate(checktheta)
            state=point_fields(m,omega,R,centers,liner,orders,waves,denoms,solve.x,target,t,incident,annuli)
            ur,ut=state.inner;hoop[j]=hoopfactor*(ur+sum(im*n*solve.x[ix(target,jn,5)]*cis(n*t) for (jn,n) in enumerate(orders)))/liner.inner_radius
            p[j]=state.soil[5];N[j]=state.liner_state[5];M[j]=state.liner_state[6]
            ls=liner_bc(reshape(state.liner_state,6,1),interface)[:,1]
            residues[:,j]=soil_bc(state.soil,interface,hydraulic)+vcat(ls,0im)
            liner_activity=sum(abs.(vcat(liner_bc(reshape(z,6,1),interface)[:,1],0im)) for z in state.liner_components)
            activities[:,j]=sum(abs.(soil_bc(z,interface,hydraulic)) for z in state.soil_components)+liner_activity
        end
        scale=vec(maximum(activities;dims=2));zero_activity=scale.==0
        all(!zero_activity[j] || all(iszero,residues[j,:]) for j in 1:5) || error("Residual on zero-activity physical row")
        residual_peak=[zero_activity[j] ? 0. : maximum(abs,residues[j,:])/scale[j] for j in 1:5]
        residual_L2=[zero_activity[j] ? 0. : norm(residues[j,:])/(sqrt(ncheck)*scale[j]) for j in 1:5]
        push!(physical,(;row_peak=residual_peak,row_L2=residual_L2,activity_peak=scale,
          zero_activity,
          scope="Independent direct boundary evaluation on720point observation grid (mostly held-out from projection), with whole-boundary summed-term activity per row"))
        push!(curves,(;theta=checktheta,inner_hoop=hoop,p,N,M,inner_hoop_normalized=hoop./incident.sigma0,
          maximum_inner_hoop=maximum(abs,hoop)/incident.sigma0))
        push!(per_mode,reshape(solve.row_residuals[(target-1)*5no+1:target*5no],5,no))
    end
    (;orders,centers,omega,R,nmax,nsample,ncheck,interface,hydraulic,coefficients=solve.x,
      condition=solve.condition,whole_residual=solve.whole_residual,per_mode_residual=per_mode,
      algebraic_refinement_history=solve.refinement_history,isolated_algebraic_components=solve.isolated_components,solve_scope=solve.solve_scope,
      physical_residual=physical,curves,incident_normalization=incident.sigma0,
      incident_centers=[incident.sample(c...).potential for c in centers],
      modal_k=[w.k for w in waves],annulus_steps=[a.steps for a in annuli],
      direct_trace_checks=trace_checks,
      lineage="Direct pointwise cross-opening Hankel fields + global boundary Fourier solve; dispersion, soil traces and liner ODE of biot_cavity.jl; no Graf-addition code imported",
      scope="Direct global reference; physical residuals and truncation are recorded for qualification. Singular material limits, half-space, unequal circles and general incidence unsupported")
end
end
