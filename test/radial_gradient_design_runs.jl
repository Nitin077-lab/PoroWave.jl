# Formulation/resolution experiment of the development (not a check). No production order upgrade.
include("annulus_hydraulic_runs.jl")
include("radial_hydraulic_runs.jl")

function lagrange_line(degree,x)
    nodes=collect(range(-1.,1.;length=degree+1))
    N=ones(degree+1);D=zeros(degree+1)
    for j in eachindex(nodes)
        for k in eachindex(nodes);k==j || (N[j]*=(x-nodes[k])/(nodes[j]-nodes[k]));end
        for k in eachindex(nodes)
            k==j && continue
            term=1/(nodes[j]-nodes[k])
            for l in eachindex(nodes);l in (j,k) || (term*=(x-nodes[l])/(nodes[j]-nodes[l]));end
            D[j]+=term
        end
    end
    N,D
end

function gradient_faces(h;profile=:uniform,liner_elements=8,far_max=.125)
    r=[2.];edge=profile==:uniform ? 3. : 2.05
    while r[end]<edge-1e-12;push!(r,min(edge,r[end]+h));end
    step=h
    if profile!=:uniform
        while r[end]<3-1e-12
            step=min(.0125,1.15step);push!(r,min(3.,r[end]+step))
        end
    end
    while r[end]<8-1e-12;step=min(far_max,1.15step);push!(r,min(8.,r[end]+step));end
    vcat(collect(range(1.9,2.;length=liner_elements+1))[1:end-1],r)
end

function gradient_fixture(h,pdegree;profile=:uniform,liner_elements=8,udegree=2)
    base=radial_hydraulic_fixture(h;fluid=:flux,pressure=:discontinuous)
    faces=gradient_faces(h;profile,liner_elements);ne=length(faces)-1;ns=ne-liner_elements
    nu=udegree*ne+1;rfdegree=pdegree+1;nf=ns*rfdegree+1
    ue=[collect(udegree*(e-1)+1:udegree*e+1) for e in 1:ne]
    fe=[e<=liner_elements ? Int[] : nu .+ collect((e-liner_elements-1)*rfdegree+1:(e-liner_elements)*rfdegree+1) for e in 1:ne]
    pe=[e<=liner_elements ? Int[] : nu+nf .+ collect((e-liner_elements-1)*(pdegree+1)+1:(e-liner_elements)*(pdegree+1)) for e in 1:ne]
    @assert all(v->eltype(v)==Int,ue)
    (;m=base.m,liner=base.liner,faces,ne,ue,fe,pe,n=nu+nf+ns*(pdegree+1),h,pdegree,rfdegree,udegree,profile,liner_elements)
end

function gradient_matrix(f;nq=7)
    I=Int[];J=Int[];V=ComplexF64[];w=2pi;ps=f.m.G
    for e in 1:f.ne
        soil=e>f.liner_elements;mat=soil ? f.m : f.liner
        ids=vcat(f.ue[e],f.fe[e],f.pe[e]);A=zeros(ComplexF64,length(ids),length(ids))
        iu=1:f.udegree+1;ir=last(iu)+1:last(iu)+f.rfdegree+1;ip=last(ir)+1:length(ids);a,b=f.faces[e:e+1];jac=(b-a)/2
        for (xi,wt) in zip(P.gauss1d(nq)...)
            N,dx=lagrange_line(f.udegree,xi);dN=dx/jac;r=(a+b)/2+jac*xi;weight=wt*jac
            ld=P.lame(mat);G=mat.G
            A[iu,iu]+=((ld+2G)*r*dN*transpose(dN)+ld*(dN*transpose(N)+N*transpose(dN))+(ld+2G)/r*N*transpose(N)-w^2*P.density(mat)*r*N*transpose(N))*weight
            if soil
                # Continuous F=r*relative displacement; DG scalar pressure.
                Nf,Df=lagrange_line(f.rfdegree,xi);Np,_=lagrange_line(f.pdegree,xi)
                Nr=Nf/r;divr=Df/(jac*r);m=f.m
                cross=-w^2*m.rho_f*r*N*transpose(Nr)*weight
                A[iu,ir]+=cross;A[ir,iu]+=transpose(cross)
                A[ir,ir]-=(w^2*m.tau*m.rho_f/m.n+im*w*m.rho_f*m.g/m.kD)*r*Nr*transpose(Nr)*weight
                up=-ps*m.alpha*r*(dN+N/r)*transpose(Np)*weight
                rp=-ps*r*divr*transpose(Np)*weight
                A[iu,ip]+=up;A[ip,iu]+=transpose(up);A[ir,ip]+=rp;A[ip,ir]+=transpose(rp)
                A[ip,ip]-=ps^2*m.invM*r*Np*transpose(Np)*weight
            end
        end
        for j in eachindex(ids),i in eachindex(ids);push!(I,ids[i]);push!(J,ids[j]);push!(V,A[i,j]);end
    end
    sparse(I,J,V,f.n,f.n)
end

function gradient_state(f,x,e,xi)
    a,b=f.faces[e:e+1];jac=(b-a)/2;r=(a+b)/2+jac*xi
    N,D=lagrange_line(f.udegree,xi);u=sum(N.*x[f.ue[e]]);du=sum(D.*x[f.ue[e]])/jac
    soil=e>f.liner_elements;mat=soil ? f.m : f.liner
    p=0im;gradp=0im;rel=0im;divr=0im
    if soil
        Np,Dp=lagrange_line(f.pdegree,xi);Nf,Df=lagrange_line(f.rfdegree,xi)
        p=f.m.G*sum(Np.*x[f.pe[e]]);gradp=f.m.G*sum(Dp.*x[f.pe[e]])/jac
        rel=sum(Nf.*x[f.fe[e]])/r;divr=sum(Df.*x[f.fe[e]])/(r*jac)
    end
    sr=(P.lame(mat)+2mat.G)*du+P.lame(mat)*u/r-(soil ? mat.alpha*p : 0.)
    (;r,u,du,p,gradp,relative=rel,divr,sr)
end

function gradient_reference(f,id)
    radii=Set{String}(["2.000000000000","8.000000000000"])
    normalization=sort(unique(vcat([@sprintf("%.12f",2+6j/400) for j in 0:400],[@sprintf("%.12f",2+.05j/100) for j in 0:100])))
    union!(radii,normalization)
    for e in f.liner_elements+1:f.ne,xi in vcat(first(P.gauss1d(7)),first(P.gauss1d(9)),[-1.,1.])
        a,b=f.faces[e:e+1];push!(radii,@sprintf("%.12f",(a+b)/2+(b-a)*xi/2))
    end
    input=joinpath(RESULTS,"g48_request_$id.json");output=joinpath(RESULTS,"g48_reference_$id.json")
    open(input,"w") do io;JSON3.write(io,(;radii=sort(collect(radii)),normalization_radii=normalization,digits=50));end
    python=get(ENV,"ANNULUS_REF_PYTHON","python3")
    run(`$python $(joinpath(ROOT,"scripts/annulus_reference_v3.py")) $input $output $(joinpath(ROOT,"reference/annulus_trusted50.json"))`)
    d=JSON3.read(read(output,String));c(z)=complex(z[1],z[2])
    refs=Dict(String(v.r)=>(total=c.(v.total),incident=c.(v.incident),relative=c(v.relative),gradp=c(v.gradp)) for v in d.rows)
    (;refs,normalization)
end

function gradient_metrics(f,x,ref,nq)
    w=2pi;d=w^2*f.m.tau*f.m.rho_f/f.m.n+im*w*f.m.rho_f*f.m.g/f.m.kD
    metrics=Dict{String,Any}()
    for region in ("all_soil","fixed_wall_band")
        peak=zeros(4)
        for key in ref.normalization
            region=="fixed_wall_band" && parse(Float64,key)>2.05+1e-10 && continue
            ex=ref.refs[key];ri=ex.relative-f.m.n*(ex.incident[2]-ex.incident[1])
            peak=max.(peak,abs.([ex.total[3]-ex.incident[3],ex.gradp,ri,d*ri]))
        end
        err=zeros(4);norms=zeros(4);maxerr=zeros(4);enderr=zeros(4)
        for e in f.liner_elements+1:f.ne
            a,b=f.faces[e:e+1]
            region=="fixed_wall_band" && a>=2.05-1e-12 && continue
            # Every designed mesh has a face at 2.05m for the local profile;
            # uniform cases also divide 0.05m exactly.
            region=="fixed_wall_band" && b>2.05+1e-10 && error("wall-band clipping required")
            for (xi,wt) in zip(P.gauss1d(nq)...)
                s=gradient_state(f,x,e,xi);ex=ref.refs[@sprintf("%.12f",s.r)]
                ri=ex.relative-f.m.n*(ex.incident[2]-ex.incident[1])
                differences=abs.([s.p-ex.total[3],s.gradp-ex.gradp,s.relative-ex.relative,s.gradp-w^2*f.m.rho_f*s.u-d*s.relative])
                reference=abs.([ex.total[3]-ex.incident[3],ex.gradp,ri,d*ri])
                weight=2pi*s.r*(b-a)*wt/2
                err+=differences.^2*weight;norms+=reference.^2*weight;maxerr=max.(maxerr,differences)
            end
            for xi in (-1.,1.)
                s=gradient_state(f,x,e,xi);ex=ref.refs[@sprintf("%.12f",s.r)]
                differences=abs.([s.p-ex.total[3],s.gradp-ex.gradp,s.relative-ex.relative,s.gradp-w^2*f.m.rho_f*s.u-d*s.relative])
                enderr=max.(enderr,differences)
            end
        end
        names=("pressure_induced","raw_total_pressure_gradient","primary_relative_induced","strong_fluid_momentum_induced_scale")
        metrics[region]=Dict(names[i]=>(;L2_percent=100sqrt(err[i]/norms[i]),sampled_maximum_percent=100maxerr[i]/peak[i],
            endpoint_maximum_percent=100enderr[i]/peak[i],absolute_sampled_maximum=maxerr[i],fixed_peak=peak[i]) for i in 1:4)
    end
    metrics
end
