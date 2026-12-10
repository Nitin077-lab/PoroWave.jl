# Diagnostic only: same continuous Q9/Q1 spaces in absolute and relative variables.
# No production implementation or acceptance inferred from experiment completion.

function hydraulic_radii(h;liner_elements=2,far_max=.5)
    liner_elements>=1 && far_max>=h>0 || error("invalid independent mesh controls")
    r=[2.]
    while r[end] < 3.0 - 1e-10;push!(r,min(3.,r[end]+h));end
    step=h
    while r[end] < 8.0 - 1e-10;step=min(far_max,1.15step);push!(r,min(8.,r[end]+step));end
    vcat(collect(range(1.9,2.;length=liner_elements+1))[1:end-1],r)
end

function hydraulic_relative_matrix(mesh,dm,mats,w;ps,nq=3)
    ii=Int[];jj=Int[];vv=ComplexF64[]
    for e in axes(mesh.E,2)
        nd=mesh.E[:,e];X=mesh.X[:,nd];m=mats[mesh.mat[e]]
        if m isa Biot
            z=P.biot_parts(X,P.lame(m),m.G,m.alpha,m.n;nq);N=P.blockmass(z.Mn);B=z.Bw/m.n
            d=2length(nd);S=zeros(ComplexF64,2d+4,2d+4);iu=1:d;ir=d+1:2d;ip=2d+1:2d+4
            S[iu,iu]=z.Kd-w^2*P.density(m)*N
            S[iu,ir]=-w^2*m.rho_f*N;S[ir,iu]=transpose(S[iu,ir])
            S[ir,ir]=-(w^2*m.tau*m.rho_f/m.n+im*w*m.rho_f*m.g/m.kD)*N
            S[iu,ip]=-ps*m.alpha*transpose(B);S[ip,iu]=transpose(S[iu,ip])
            S[ir,ip]=-ps*transpose(B);S[ip,ir]=transpose(S[ir,ip])
            S[ip,ip]=-ps^2*m.invM*z.Cpp
        else
            S=P.elastic_matrix(X,m,w;nq)
        end
        dofs=P.elemdofs(dm,nd,m)
        for b in eachindex(dofs),a in eachindex(dofs)
            push!(ii,dofs[a]);push!(jj,dofs[b]);push!(vv,S[a,b])
        end
    end
    sparse(ii,jj,vv,dm.n,dm.n)
end

function hydraulic_fixture(segments,h,variables;liner_elements=2,far_max=.5)
    metadata=JSON3.read(read(joinpath(ROOT,"results/axisym_ref.json"),String));a=metadata.material
    m=Biot(G=a.G,nu=a.nu,n=a.n,rho_s=a.rho_s,rho_f=a.rho_f,alpha=a.alpha,M=a.Q,kD=a.k_Darcy,g=a.g)
    liner=Elastic(E=2.6e10,nu=.2,rho=2500.)
    radii=hydraulic_radii(h;liner_elements,far_max);mesh=P.polar_mesh(;radii,Nth=segments,mats=vcat(fill(2,liner_elements),fill(1,length(radii)-1-liner_elements)))
    mats=Any[m,liner];dm=P.build_dofs(mesh,mats)
    (;m,mesh,mats,dm,h,segments,variables,liner_elements,far_max)
end

hydraulic_suffix(f)=hasproperty(f,:case_id) ? f.case_id : "N$(f.segments)_h$(f.h)"

function hydraulic_quadrature(f,e,nq;band=false)
    band || return P.gauss2d(nq)
    X=f.mesh.X[:,f.mesh.E[:,e]];gx,gw=P.gauss1d(nq);points=Tuple{Float64,Float64,Float64}[]
    for (eta,we) in zip(gx,gw)
        ra=norm(X*first(P.shape_q9(-1.,eta)));rb=norm(X*first(P.shape_q9(1.,eta)))
        rc=norm(X*first(P.shape_q9(0.,eta)))
        rb>ra && abs(rc-(ra+rb)/2)<1e-10 || error("radial clipping requires separable affine radial mapping")
        lo=max(-1.,(2.0-(ra+rb)/2)*2/(rb-ra));hi=min(1.,(2.05-(ra+rb)/2)*2/(rb-ra))
        hi>lo || continue
        for (q,wq) in zip(gx,gw)
            xi=(lo+hi)/2+(hi-lo)*q/2
            push!(points,(xi,eta,we*wq*(hi-lo)/2))
        end
    end
    points
end

function hydraulic_request(f)
    radii=Set{String}(["2.000000000000","8.000000000000"])
    liner_radii=Set{String}()
    if hasproperty(f,:interface_reference) && f.interface_reference
        # Analytic continuation onto the actual polynomial circle is explicit.
        for e in ((f.liner_elements-1)*f.segments+1):f.liner_elements*f.segments
            X=f.mesh.X[:,f.mesh.E[:,e]]
            for nq in (5,7,9),eta in first(P.gauss1d(nq))
                N,_=P.shape_q9(1.,eta)
                pos=[sum(N[k]*X[j,k] for k in eachindex(N)) for j in 1:2]
                key=@sprintf("%.12f",hypot(pos...));push!(radii,key);push!(liner_radii,key)
            end
        end
    end
    for e in axes(f.mesh.E,2)
        f.mesh.mat[e]==1 || continue
        X=f.mesh.X[:,f.mesh.E[:,e]]
        observation_nqs=hasproperty(f,:observation_nqs) ? f.observation_nqs : (3,5)
        for nq in observation_nqs,band in (false,true),(xi,eta,_) in hydraulic_quadrature(f,e,nq;band)
            N,_=P.shape_q9(xi,eta)
            # Match the observer's scalar accumulation exactly. Matrix BLAS accumulation
            # can round across the final decimal in the reference-coordinate key.
            pos=[sum(N[k]*X[j,k] for k in eachindex(N)) for j in 1:2]
            push!(radii,@sprintf("%.12f",hypot(pos...)))
        end
        if hasproperty(f,:gradient_endpoint_reference) && f.gradient_endpoint_reference
            for xi in (-1.,1.),eta in first(P.gauss1d(7))
                N,_=P.shape_q9(xi,eta)
                pos=[sum(N[k]*X[j,k] for k in eachindex(N)) for j in 1:2]
                push!(radii,@sprintf("%.12f",hypot(pos...)))
            end
        end
        # High-order exact-curve values for normal-flux moment projection.
        if all(k->k in f.mesh.sets[:outer],f.mesh.E[[2,3],e])
            for nq in (8,12),eta in first(P.gauss1d(nq))
                N,_=P.shape_q9(1.,eta)
                pos=[sum(N[k]*X[j,k] for k in eachindex(N)) for j in 1:2]
                push!(radii,@sprintf("%.12f",hypot(pos...)))
            end
        end
    end
    # A single independent reference-normalization grid for every candidate mesh.
    normalization=sort(unique(vcat([@sprintf("%.12f",2+6j/400) for j in 0:400],
                                 [@sprintf("%.12f",2+.05j/100) for j in 0:100])))
    union!(radii,normalization)
    request=joinpath(RESULTS,"hydraulic_ref_request_$(hydraulic_suffix(f)).json")
    output=joinpath(RESULTS,"hydraulic_ref_$(hydraulic_suffix(f)).json")
    open(request,"w") do io;JSON3.write(io,(;radii=sort(collect(radii)),liner_radii=sort(collect(liner_radii)),normalization_radii=normalization,digits=50));end
    # This helper is executed only by the remote test runner.
    python=get(ENV,"ANNULUS_REF_PYTHON","python3")
    run(`$python $(joinpath(ROOT,"scripts/annulus_reference_v3.py")) $request $output $(joinpath(ROOT,"reference/annulus_trusted50.json"))`)
    data=JSON3.read(read(output,String));c(z)=complex(z[1],z[2])
    refs=Dict(String(v.r)=>(total=c.(v.total),incident=c.(v.incident),relative=c(v.relative),gradp=c(v.gradp)) for v in data.rows)
    liner_refs=Dict(String(v.r)=>c.(v.state) for v in data.liner_rows)
    (;refs,liner_refs,data,output,normalization)
end

function hydraulic_solve(f,reference;nq=3)
    m,mesh,dm=f.m,f.mesh,f.dm;c=P.Constraints();outer=reference.refs["8.000000000000"]
    for k in mesh.sets[:outer]
        theta=atan(mesh.X[2,k],mesh.X[1,k]);direction=[cos(theta),sin(theta)]
        P.fixnode!(c,dm,k,(U=outer.total[1]*direction,W=(f.variables==:absolute ? outer.total[2] : outer.relative)*direction,P=0.))
    end
    wall=mesh.sets[Symbol("ring_$(f.liner_elements+1)")]
    for k in wall
        theta=atan(mesh.X[2,k],mesh.X[1,k]);nx,ny=cos(theta),sin(theta)
        if f.variables==:absolute
            P.seal!(c,k,nx,ny)
        elseif abs(nx)>=abs(ny)
            P.mpc!(c,dm.W[1,k],[(dm.W[2,k],-ny/nx)])
        else
            P.mpc!(c,dm.W[2,k],[(dm.W[1,k],-nx/ny)])
        end
    end
    A=f.variables==:absolute ? P.assemble(mesh,dm,f.mats,2pi;ps=m.G,nq) : hydraulic_relative_matrix(mesh,dm,f.mats,2pi;ps=m.G,nq)
    T,g=P.transformation(dm,c);diagnostics=Dict{String,Any}()
    x,nred=P.solve_constrained(A,zeros(ComplexF64,dm.n),T,g;refine=3,diagnostics)
    (;x,nred,diagnostics)
end

function hydraulic_sample(f,x,e,xi,eta,w)
    nd=f.mesh.E[:,e];X=f.mesh.X[:,nd];ue=x[P.elemdofs(f.dm,nd,f.m)]
    v=P.biot_point(X,f.m,ue,xi,eta;ps=f.m.G);N,dN=P.shape_q9(xi,eta)
    dp=zeros(2,4)
    for k in 1:4
        sx,sy=P.REF_XI[k],P.REF_ETA[k]
        dp[1,k]=sx*(1+sy*eta)/4;dp[2,k]=sy*(1+sx*xi)/4
    end
    J=X*transpose(dN);grad=transpose(J)\(dp*(f.m.G*x[f.dm.P[nd[1:4]]]))
    rel=f.variables==:absolute ? f.m.n*(v.W-v.U) : v.W
    radius=hypot(v.x,v.y);direction=[v.x,v.y]/radius;tangent=[-direction[2],direction[1]]
    dr=P.jacobian(X,dN)[1]
    (;radius,x=v.x,y=v.y,weight=w*dr,U=v.U,relative=rel,p=v.p,gradp=grad,
        radial_relative=sum(rel.*direction),tangential_relative=sum(rel.*tangent),e,xi,eta)
end

function hydraulic_metrics(f,run,reference,nq;sampler=hydraulic_sample,save_prefix="g37",save_raw=true)
    # Fixed physical wall band2..2.05m, not a shrinking first element layer.
    rows=NamedTuple[]
    for e in axes(f.mesh.E,2)
        f.mesh.mat[e]==1 || continue
        for (xi,eta,w) in P.gauss2d(nq);push!(rows,sampler(f,run.x,e,xi,eta,w));end
    end
    wallrows=NamedTuple[]
    for e in axes(f.mesh.E,2)
        f.mesh.mat[e]==1 || continue
        for (xi,eta,w) in hydraulic_quadrature(f,e,nq;band=true);push!(wallrows,sampler(f,run.x,e,xi,eta,w));end
    end
    regions=Dict{String,Any}();d=complex((2pi)^2*f.m.tau*f.m.rho_f/f.m.n,2pi*f.m.rho_f*f.m.g/f.m.kD)
    for (name,selected) in (("all_soil",rows),("fixed_wall_band",wallrows))
        sums=zeros(7);maxima=zeros(7);peaks=zeros(7);worst=nothing;worstnorm=-1.
        for key in reference.normalization
            radius=parse(Float64,key);name=="fixed_wall_band" && radius>2.05+1e-10 && continue
            r=reference.refs[key];pp=abs(r.total[3]-r.incident[3]);rp=abs(r.relative-f.m.n*(r.incident[2]-r.incident[1]));gp=abs(r.gradp)
            peaks=max.(peaks,[pp,rp,rp,rp,gp,rp,abs(d)*rp])
        end
        for v in selected
            r=reference.refs[@sprintf("%.12f",v.radius)];direction=[v.x,v.y]/v.radius
            rex=r.relative*direction;ri=f.m.n*(r.incident[2]-r.incident[1])*direction;uref=r.total[1]*direction
            pex=r.total[3];pinc=r.incident[3];gradex=r.gradp*direction
            # raw momentum discrepancy and implied constitutive relative field
            implied=(v.gradp-(2pi)^2*f.m.rho_f*v.U)/d
            errors=[abs(v.p-pex),norm(v.relative-rex),abs(v.radial_relative-r.relative),abs(v.tangential_relative),
                norm(v.gradp-gradex),norm(implied-rex),norm(v.gradp-(2pi)^2*f.m.rho_f*v.U-d*v.relative)]
            scales=[abs(pex-pinc),norm(rex-ri),norm(rex-ri),norm(rex-ri),norm(gradex),norm(rex-ri),abs(d)*norm(rex-ri)]
            sums[1:7]+=errors.^2*v.weight # reference denominator separately below
            maxima=max.(maxima,errors)
            if errors[2]>worstnorm;worst=v;worstnorm=errors[2];end
        end
        den=zeros(7)
        for v in selected
            r=reference.refs[@sprintf("%.12f",v.radius)];ps=abs(r.total[3]-r.incident[3]);rs=abs(r.relative-f.m.n*(r.incident[2]-r.incident[1]));gp=abs(r.gradp)
            den+=[ps^2,rs^2,rs^2,rs^2,gp^2,rs^2,abs2(d)*rs^2]*v.weight
        end
        labels=("pressure_induced","relative_vector_induced","relative_radial_induced","spurious_tangential_relative",
          "total_pressure_gradient","gradient_implied_relative_induced","strong_fluid_momentum")
        stats=Dict{String,Any}(labels[j]=>Dict("L2_percent"=>100sqrt(sums[j]/den[j]),"maximum_percent"=>100maxima[j]/peaks[j],
            "absolute_maximum"=>maxima[j],"fixed_reference_peak"=>peaks[j]) for j in 1:7)
        stats["worst_relative_point"]=worst
        stats["integrated_area_m2"]=sum(v.weight for v in selected)
        stats["observation_domain"]=name=="fixed_wall_band" ? "Exact physical radius2..2.05m, radially clipped before quadrature; no whole-weight point cutoff." : "All mapped soil elements."
        p=stats["pressure_induced"];q=stats["relative_vector_induced"]
        stats["pressure_criteria_pass"]=p["L2_percent"]<=1 && p["maximum_percent"]<=3
        stats["relative_motion_criteria_pass"]=q["L2_percent"]<=1 && q["maximum_percent"]<=3
        stats["coupled_field_qualification"]=stats["pressure_criteria_pass"] && stats["relative_motion_criteria_pass"]
        regions[name]=stats
    end
    # Direct raw normal trace on the actual curved interface, no nodal averaging.
    trace=Any[];gx,gw=P.gauss1d(5);integrated=0im;maximum_leak=0.;leak2=0.;edge_length=0.
    for e in f.liner_elements*f.segments+1:(f.liner_elements+1)*f.segments
        X=f.mesh.X[:,f.mesh.E[:,e]]
        for (eta,w) in zip(gx,gw)
            v=sampler(f,run.x,e,-1.,eta,0.);_,dN=P.shape_q9(-1.,eta)
            tangent=X*dN[2,:];normal=[-tangent[2],tangent[1]];jac=norm(normal);normal/=jac
            leak=sum(v.relative.*normal);maximum_leak=max(maximum_leak,abs(leak));integrated+=leak*w*jac;leak2+=abs2(leak)*w*jac;edge_length+=w*jac
            push!(trace,(;eta,e,radius=v.radius,normal_relative=leak,p=v.p,relative=v.relative))
        end
    end
    regions["interface_raw_trace"]=(;maximum_normal_relative_m=maximum_leak,
        integrated_relative_m2=integrated,edge_L2_normal_relative_m=sqrt(leak2/edge_length),edge_length_m=edge_length,samples=trace,scope="Normal trace on mapped curved boundary; sealed continuum value zero. No recovery.")
    save_raw && save_result("$(save_prefix)_raw_$(f.variables)_$(hydraulic_suffix(f))_q$(nq)",(;rows,wallrows,scope="Raw primary fields at all sampled points; no recovery or phase fitting."))
    regions
end
