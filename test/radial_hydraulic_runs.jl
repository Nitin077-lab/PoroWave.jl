# Exact cylindrical geometry, one radial degree of freedom per phase.
# Diagnostic reduction of the SAME axisymmetric continuum, not a tunnel API.

function radial_hydraulic_fixture(h;fluid=:relative,pressure=:continuous)
    a=JSON3.read(read(joinpath(ROOT,"results/axisym_ref.json"),String)).material
    m=Biot(G=a.G,nu=a.nu,n=a.n,rho_s=a.rho_s,rho_f=a.rho_f,alpha=a.alpha,M=a.Q,kD=a.k_Darcy,g=a.g)
    liner=Elastic(E=2.6e10,nu=.2,rho=2500.)
    faces=hydraulic_radii(h);ne=length(faces)-1;nn=2ne+1
    coordinates=sort(vcat(faces,[(faces[e]+faces[e+1])/2 for e in 1:ne]))
    ue=[collect(2*e-1:2*e+1) for e in 1:ne]
    # Index order of quadratic basis is left, middle, right.
    f=zeros(Int,3,ne);p=zeros(Int,2,ne);nf=2(ne-2)+1
    for e in 3:ne;f[:,e]=nn .+ collect(2(e-3)+1:2(e-3)+3);end
    np=pressure==:continuous ? ne-1 : 2(ne-2)
    for e in 3:ne
        p[:,e]=nn+nf .+ (pressure==:continuous ? [e-2,e-1] : [2(e-3)+1,2(e-3)+2])
    end
    (;m,liner,faces,coordinates,ue,f,p,ne,n=nn+nf+np,h,fluid,pressure)
end

radial_basis(x)=([x*(x-1)/2,1-x^2,x*(x+1)/2],[x-.5,-2x,x+.5])

function radial_hydraulic_matrix(f;nq=5)
    ii=Int[];jj=Int[];vv=ComplexF64[];w=2pi;ps=f.m.G;gx,gw=P.gauss1d(nq)
    for e in 1:f.ne
        soil=e>2;mat=soil ? f.m : f.liner;d=soil ? vcat(f.ue[e],f.f[:,e],f.p[:,e]) : f.ue[e]
        A=zeros(ComplexF64,length(d),length(d));a,b=f.faces[e:e+1];jac=(b-a)/2
        for (xi,wt) in zip(gx,gw)
            N,dref=radial_basis(xi);dN=dref/jac;r=(a+b)/2+jac*xi;weight=wt*jac
            ld=P.lame(mat);G=mat.G
            # Exact cylindrical skeleton weak form (per radian, unit length).
            A[1:3,1:3]+=((ld+2G)*r*dN*transpose(dN)+ld*(dN*transpose(N)+N*transpose(dN))+(ld+2G)/r*N*transpose(N)-w^2*P.density(mat)*r*N*transpose(N))*weight
            if soil
                m=f.m;Np=[(1-xi)/2,(1+xi)/2]
                Nr=f.fluid==:flux ? N/r : N
                divr=f.fluid==:flux ? dN/r : dN+N/r
                cross=-w^2*m.rho_f*r*N*transpose(Nr)*weight
                A[1:3,4:6]+=cross;A[4:6,1:3]+=transpose(cross)
                A[4:6,4:6]-=(w^2*m.tau*m.rho_f/m.n+im*w*m.rho_f*m.g/m.kD)*r*Nr*transpose(Nr)*weight
                up=-ps*m.alpha*r*(dN+N/r)*transpose(Np)*weight
                rp=-ps*r*divr*transpose(Np)*weight
                A[1:3,7:8]+=up;A[7:8,1:3]+=transpose(up)
                A[4:6,7:8]+=rp;A[7:8,4:6]+=transpose(rp)
                A[7:8,7:8]-=ps^2*m.invM*r*Np*transpose(Np)*weight
            end
        end
        for b in eachindex(d),a in eachindex(d);push!(ii,d[a]);push!(jj,d[b]);push!(vv,A[a,b]);end
    end
    sparse(ii,jj,vv,f.n,f.n)
end

function radial_hydraulic_reference(f)
    radii=Set{String}(["2.000000000000","8.000000000000"])
    for e in 3:f.ne,(xi,_) in zip(P.gauss1d(5)...)
        a,b=f.faces[e:e+1];r=(a+b)/2+(b-a)*xi/2;push!(radii,@sprintf("%.12f",r))
    end
    normalization=sort(unique(vcat([@sprintf("%.12f",2+6j/400) for j in 0:400],[@sprintf("%.12f",2+.05j/100) for j in 0:100])))
    union!(radii,normalization)
    input=joinpath(RESULTS,"radial_reference_request_h$(f.h).json");output=joinpath(RESULTS,"radial_reference_h$(f.h).json")
    open(input,"w") do io;JSON3.write(io,(;radii=sort(collect(radii)),normalization_radii=normalization,digits=50));end
    python=get(ENV,"ANNULUS_REF_PYTHON","python3")
    run(`$python $(joinpath(ROOT,"scripts/annulus_reference_v3.py")) $input $output $(joinpath(ROOT,"reference/annulus_trusted50.json"))`)
    d=JSON3.read(read(output,String));c(z)=complex(z[1],z[2])
    refs=Dict(String(v.r)=>(total=c.(v.total),incident=c.(v.incident),relative=c(v.relative),gradp=c(v.gradp)) for v in d.rows)
    (;refs,data=d,output,normalization)
end

function radial_hydraulic_solve(f,reference)
    c=P.Constraints();o=reference.refs["8.000000000000"]
    P.fix!(c,f.ue[end][end],o.total[1]);P.fix!(c,f.f[1,3],0.)
    P.fix!(c,f.f[3,end],o.relative*(f.fluid==:flux ? 8. : 1.))
    dm=P.DofMap(zeros(Int,2,1),zeros(Int,2,1),zeros(Int,1),f.n)
    T,g=P.transformation(dm,c);A=radial_hydraulic_matrix(f);diagnostics=Dict{String,Any}()
    x,nred=P.solve_constrained(A,zeros(ComplexF64,f.n),T,g;refine=3,diagnostics)
    (;x,nred,diagnostics)
end

function radial_hydraulic_observe(f,run,ref)
    samples=Any[];contents=ComplexF64[];divergences=ComplexF64[];gx,gw=P.gauss1d(5)
    for e in 3:f.ne
        a,b=f.faces[e:e+1];jac=(b-a)/2;ue=run.x[f.ue[e]];re=run.x[f.f[:,e]];pe=f.m.G*run.x[f.p[:,e]]
        content=0im;balance=0im
        for (xi,wt) in zip(gx,gw)
            r=(a+b)/2+jac*xi;N,dref=radial_basis(xi);dN=dref/jac;Np=[(1-xi)/2,(1+xi)/2]
            u=sum(N.*ue);du=sum(dN.*ue);p=sum(Np.*pe)
            rel=sum(N.*re)/(f.fluid==:flux ? r : 1.)
            divr=f.fluid==:flux ? sum(dN.*re)/r : sum(dN.*re)+rel/r
            gp=(pe[2]-pe[1])/(b-a)
            content+=(f.m.alpha*(du+u/r)+f.m.invM*p)*r*wt*jac
            balance+=(f.m.alpha*(du+u/r)+f.m.invM*p+divr)*r*wt*jac
            exact=ref.refs[@sprintf("%.12f",r)]
            push!(samples,(;r,weight=2pi*r*wt*jac,u,p,relative=rel,gradp=gp,exact_p=exact.total[3],exact_relative=exact.relative,
                incident_p=exact.incident[3],incident_relative=f.m.n*(exact.incident[2]-exact.incident[1])))
        end
        endpoints=f.fluid==:flux ? re[[1,3]] : [a*re[1],b*re[3]]
        outward=endpoints[2]-endpoints[1]
        push!(contents,content);push!(divergences,outward)
        @test abs(balance-content-outward)<1e-14 # divergence theorem, independent of matrix
    end
    metrics=Dict{String,Any}()
    for (name,rows) in (("all_soil",samples),("fixed_wall_band",filter(v->v.r<=2.05+1e-10,samples)))
        pn=qn=pe=qe=0.;pm=qm=0.;ppeak=qpeak=0.
        for key in ref.normalization
            name=="fixed_wall_band" && parse(Float64,key)>2.05+1e-10 && continue
            r=ref.refs[key];ppeak=max(ppeak,abs(r.total[3]-r.incident[3]));qpeak=max(qpeak,abs(r.relative-f.m.n*(r.incident[2]-r.incident[1])))
        end
        for r in rows
            pe+=abs2(r.p-r.exact_p)*r.weight;pn+=abs2(r.exact_p-r.incident_p)*r.weight
            qe+=abs2(r.relative-r.exact_relative)*r.weight;qn+=abs2(r.exact_relative-r.incident_relative)*r.weight
            pm=max(pm,abs(r.p-r.exact_p));qm=max(qm,abs(r.relative-r.exact_relative))
        end
        p=(L2_percent=100sqrt(pe/pn),maximum_percent=100pm/ppeak,absolute_maximum_Pa=pm,fixed_peak_Pa=ppeak)
        q=(L2_percent=100sqrt(qe/qn),maximum_percent=100qm/qpeak,absolute_maximum_m=qm,fixed_peak_m=qpeak)
        metrics[name]=(;pressure=p,relative=q,pressure_criteria_pass=p.L2_percent<=1 && p.maximum_percent<=3,
            relative_criteria_pass=q.L2_percent<=1 && q.maximum_percent<=3)
    end
    balance=contents+divergences;activity=sum(abs,contents)+sum(abs,divergences)
    closure=(absolute_maximum_m2=maximum(abs,balance),activity_m2=activity,relative_percent=activity==0 ? 0. : 100sum(abs,balance)/activity)
    save_result("g38_raw_$(f.fluid)_$(f.pressure)_h$(f.h)",(;samples,contents,divergences,closure))
    (;metrics,closure)
end
