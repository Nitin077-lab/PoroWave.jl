"Bounded static verification input: imported Q9 mesh, prescribed outer displacement, traction-free wall."
struct StaticVerificationProblem
    definition::Dict{String,Any}
    mesh::Mesh
    material::Any
    outer_values::Dict{Int,Vector{ComplexF64}}
    backend::Symbol
    nq::Int
    limit::Symbol
    liner::Any
end
StaticVerificationProblem(d,mesh,material,outer_values,backend,nq,limit)=StaticVerificationProblem(d,mesh,material,outer_values,backend,nq,limit,nothing)
function StaticVerificationProblem(d0::AbstractDict;basedir=pwd())
    d=plain(d0)
    check_keys(d,("schema","mesh","material","limit","outer_displacement","solver","meta","liner","opening"),"static verification")
    haskey(d,"liner") && return lined_static_problem(d;basedir)
    haskey(d,"opening") && perr("opening applies to a lined static verification")
    d["schema"]=="porowave-static-verification/1" || perr("Wrong static verification schema")
    spec=getreq(d,"mesh","static verification");check_keys(spec,("gmsh","sha256"),"mesh")
    path=abspath(joinpath(basedir,str(spec,"gmsh","mesh")))
    isfile(path) && bytes2hex(sha256(read(path)))==str(spec,"sha256","mesh") || perr("Static mesh SHA mismatch")
    mesh=read_gmsh(path;geometry=:general,halfspace=false,canonical=[("wall",1)],
        materials=Dict("soil"=>1),regions=Dict("interior"=>:interior))
    size(mesh.E,1)==9 && all(==(1),mesh.mat) && all(==(:interior),mesh.region) || perr("Static verification requires unlined interior Q9 mesh")
    !isempty(mesh.sets[:outer]) && !isempty(mesh.sets[:wall]) && isempty(intersect(mesh.sets[:outer],mesh.sets[:wall])) || perr("Distinct nonempty outer/wall boundaries required")
    lim=Symbol(str(d,"limit","static verification";options=("drained","ideal_undrained")))
    md=getreq(d,"material","static verification");check_keys(md,("G","nu"),"material")
    G=num(md,"G","material";positive=true);nu=num(md,"nu","material")
    -1<nu<.5 || perr("Skeleton nu must lie in (-1,.5)")
    mat=lim===:drained ? Elastic(;G,nu,rho=1.) :
        Biot(;G,nu,n=.35,rho_s=1.,rho_f=1.,alpha=1.,invM=0.,kD=1.)
    rows=getreq(d,"outer_displacement","static verification");rows isa AbstractVector || perr("outer_displacement must be an array")
    vals=Dict{Int,Vector{ComplexF64}}()
    for row in rows
        check_keys(row,("node","U"),"outer displacement")
        k=int(row,"node","outer displacement";positive=true)
        k in mesh.sets[:outer] && !haskey(vals,k) || perr("Duplicate/non-outer prescribed node")
        u=getreq(row,"U","outer displacement")
        u isa AbstractVector && length(u)==2 || perr("Two displacement components required")
        vals[k]=[cplx_in(v,"outer U") for v in u]
    end
    Set(keys(vals))==Set(mesh.sets[:outer]) || perr("Every outer node must be prescribed exactly once")
    so=get(d,"solver",Dict{String,Any}());check_keys(so,("backend","nq"),"solver")
    backend=Symbol(str(so,"backend","solver";default="umfpack",options=("umfpack","mumps")))
    nq=int(so,"nq","solver";default=4,positive=true);3<=nq<=8 || perr("Static quadrature must be3–8")
    StaticVerificationProblem(d,mesh,mat,vals,backend,nq,lim)
end
"""
Lined static verification (optional schema keys `liner` = {E, nu} and `opening` = an opening specification as in
schema-2 problem files): imported Q9 mesh with material groups soil and liner, bonded lining (shared interface
nodes), outer displacement prescribed, traction-free intrados. Ideal undrained: W = U at every node of the ground.
"""
function lined_static_problem(d;basedir)
    spec=getreq(d,"mesh","static verification");check_keys(spec,("gmsh","sha256"),"mesh")
    path=abspath(joinpath(basedir,str(spec,"gmsh","mesh")))
    isfile(path) && bytes2hex(sha256(read(path)))==str(spec,"sha256","mesh") || perr("Static mesh SHA mismatch")
    mesh=read_gmsh(path;geometry=:general,halfspace=false,canonical=[("wall",1),("liner_inner",2)],
        materials=Dict("soil"=>1,"liner"=>2),regions=Dict("interior"=>:interior))
    size(mesh.E,1)==9 && all(m->m in (1,2),mesh.mat) && any(==(2),mesh.mat) && all(==(:interior),mesh.region) || perr("Lined static verification requires an interior Q9 mesh with soil and liner")
    !isempty(mesh.sets[:outer]) && !isempty(mesh.sets[:wall]) && !isempty(mesh.sets[:liner_inner]) || perr("Outer, wall and liner_inner boundaries required")
    Set(mesh.sets[:wall])==Set(mesh.sets[:liner_outer]) || perr("Lined static verification requires a bonded (shared-node) interface")
    lim=Symbol(str(d,"limit","static verification";options=("drained","ideal_undrained")))
    md=getreq(d,"material","static verification");check_keys(md,("G","nu"),"material")
    G=num(md,"G","material";positive=true);nu=num(md,"nu","material");-1<nu<.5 || perr("Skeleton nu must lie in (-1,.5)")
    mat=lim===:drained ? Elastic(;G,nu,rho=1.) : Biot(;G,nu,n=.35,rho_s=1.,rho_f=1.,alpha=1.,invM=0.,kD=1.)
    ld=getreq(d,"liner","static verification");check_keys(ld,("E","nu"),"liner")
    El=num(ld,"E","liner";positive=true);nul=num(ld,"nu","liner");-1<nul<.5 || perr("Liner nu must lie in (-1,.5)")
    liner=Elastic(;E=El,nu=nul,rho=1.)
    if haskey(d,"opening")
        od=d["opening"];od isa AbstractDict || perr("opening must be an object")
        check_keys(od,("center","shape","R","aspect","tl","fillet","profile"),"opening")
        kw=Dict{Symbol,Any}(:center=>Tuple(Float64.(getreq(od,"center","opening"))),:shape=>Symbol(str(od,"shape","opening";options=("circle","rounded_rectangle","ellipse","horseshoe"))),
            :R=>num(od,"R","opening";positive=true),:tl=>num(od,"tl","opening";positive=true),:Nth=>64,:Nl=>4)
        haskey(od,"aspect") && (kw[:aspect]=num(od,"aspect","opening";positive=true))
        haskey(od,"fillet") && (kw[:fillet]=num(od,"fillet","opening";positive=true))
        haskey(od,"profile") && (kw[:profile]=Dict(k=>(v===nothing ? nothing : Float64(v)) for (k,v) in od["profile"]))
        ex=maximum(hypot(mesh.X[1,k]-kw[:center][1],mesh.X[2,k]-kw[:center][2]) for k in mesh.sets[:wall])
        kw[:Ls]=2ex
        o=try opening_spec((;kw...)) catch err; err isa ArgumentError ? perr("opening: ",err.msg) : rethrow() end
        mesh.info[:openings]=[o]
        mesh.info[:liner_elements]=[o.shape in (:ellipse,:horseshoe) ? general_liner_elements(mesh,o) : findall(==(2),mesh.mat)]
        for (name,set) in ((:wall_1,:wall),(:liner_inner_1,:liner_inner),(:liner_outer_1,:liner_outer))
            mesh.sets[name]=mesh.sets[set];haskey(mesh.info[:edges],string(set)) && (mesh.info[:edges][string(name)]=mesh.info[:edges][string(set)])
        end
        length(mesh.info[:liner_elements][1])==count(==(2),mesh.mat) || perr("Liner elements do not match the declared opening")
    end
    rows=getreq(d,"outer_displacement","static verification");rows isa AbstractVector || perr("outer_displacement must be an array")
    vals=Dict{Int,Vector{ComplexF64}}()
    for row in rows
        check_keys(row,("node","U"),"outer displacement")
        k=int(row,"node","outer displacement";positive=true)
        k in mesh.sets[:outer] && !haskey(vals,k) || perr("Duplicate/non-outer prescribed node")
        u=getreq(row,"U","outer displacement")
        u isa AbstractVector && length(u)==2 || perr("Two displacement components required")
        vals[k]=[cplx_in(v,"outer U") for v in u]
    end
    Set(keys(vals))==Set(mesh.sets[:outer]) || perr("Every outer node must be prescribed exactly once")
    so=get(d,"solver",Dict{String,Any}());check_keys(so,("backend","nq"),"solver")
    backend=Symbol(str(so,"backend","solver";default="umfpack",options=("umfpack","mumps")))
    nq=int(so,"nq","solver";default=4,positive=true);3<=nq<=8 || perr("Static quadrature must be3–8")
    StaticVerificationProblem(d,mesh,mat,vals,backend,nq,lim,liner)
end

function solve(p::StaticVerificationProblem;verbose=false,max_backward_error::Real=DEFAULT_MAX_BACKWARD_ERROR)
    t=time();mesh=p.mesh;mats=p.liner===nothing ? Any[p.material] : Any[p.material,p.liner];dm=build_dofs(mesh,mats);ps=p.material.G
    # Ideal undrained static limit is W=U everywhere, invM=0, alpha=1.
    # It gives a Q9/Q1 incompressible elastic saddle point. No finite penalty,
    # arbitrary pressure pin, inertial regularization, or tiny-frequency proxy.
    masters=collect(1:dm.n)
    if p.limit===:ideal_undrained
        for k in axes(mesh.X,2),j in 1:2;dm.W[j,k]>0 && (masters[dm.W[j,k]]=dm.U[j,k]);end
    end
    fixed=Dict{Int,ComplexF64}()
    for (k,u) in p.outer_values,j in 1:2;fixed[dm.U[j,k]]=u[j];end
    free=sort!(setdiff(unique(masters),collect(keys(fixed))));col=Dict(v=>i for (i,v) in enumerate(free))
    ii=Int[];jj=Int[];g=zeros(ComplexF64,dm.n)
    for d in 1:dm.n
        q=masters[d]
        if haskey(fixed,q);g[d]=fixed[q];else;push!(ii,d);push!(jj,col[q]);end
    end
    T=sparse(ii,jj,ones(length(ii)),dm.n,length(free))
    A=assemble(mesh,dm,mats,0.;ps,nq=p.nq);f=zeros(ComplexF64,dm.n);diagnostics=Dict{String,Any}()
    x,n=solve_constrained(A,f,T,g;backend=p.backend,diagnostics,max_backward_error)
    (;problem=p,mesh,dm,mats,x,T,g,ps,omega=0.,diagnostics,reduced_dofs=n,elapsed_s=time()-t,
      scope="Static traction-free opening with only outer displacement prescribed; ideal undrained limit constrains W=U globally")
end
