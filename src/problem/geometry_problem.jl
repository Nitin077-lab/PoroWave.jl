# Schema2 extends the input interface without reinterpreting schema1 files.
struct GeometryProblem
    definition::Dict{String,Any}
    mesh::Mesh
    soil::Any
    liner::Any
    omega::Float64
    inc::Any
    pml::PML
    hydraulics::Dict{Symbol,Symbol}
    leakance::Dict{Symbol,Float64}
    solver::SolverOptions
    outputs::Vector{OutputSpec}
    meta::Dict{String,Any}
end

function GeometryProblem(d0::AbstractDict;basedir=pwd())
    d=plain(d0)
    check_keys(d,("schema","mesh","materials","assign","regions","bcs","loading","pml","analysis","solver","outputs","meta"),"problem")
    d["schema"]=="porowave-problem/2" || perr("Expected schema2")
    md=getreq(d,"materials","problem");md isa AbstractDict || perr("materials must be an object")
    mats=Dict(k=>parse_material(k,v) for (k,v) in md)
    assign=getreq(d,"assign","problem");check_keys(assign,("soil","liner"),"assign")
    all(v->v isa String && haskey(mats,v),values(assign)) || perr("Unknown assigned material")
    solver=parse_solver(get(d,"solver",nothing),"solver")
    soil=with_inertia(mats[getreq(assign,"soil","assign")],solver.inertia);lin=haskey(assign,"liner") ? mats[assign["liner"]] : nothing
    lin===nothing || lin isa Elastic || perr("Liner must be elastic")
    # Hydraulic conditions participate in generated-mesh design. Set existence
    # is checked after generation; imported and historical tunnel meshes remain
    # unchanged. Explicit drainage_refinement=1 preserves an old design.
    bcs=getreq(d,"bcs","problem");bcs isa AbstractVector || perr("bcs must be a list")
    design_hydraulics=Dict{Symbol,Symbol}()
    for b in bcs
        b isa AbstractDict && get(b,"type",nothing)=="leaky" ? parse_leakance(b,"boundary") : check_keys(b,("type","set"),"boundary")
        ty=Symbol(str(b,"type","boundary";options=("dirichlet","sealed","drained","leaky")));set=Symbol(str(b,"set","boundary"))
        if ty!==:dirichlet
            haskey(design_hydraulics,set) && perr("Duplicate hydraulic set ",set)
            # Generated-mesh design treats a leaky wall like a free-draining one (halved wall step, conservative).
            design_hydraulics[set]=ty===:leaky ? :drained : ty
        end
    end
    spec=getreq(d,"mesh","problem");spec isa AbstractDict || perr("mesh must be an object")
    general=haskey(spec,"gmsh");generator=get(spec,"generator",nothing)
    if general || generator=="opening_mesh"
        check_keys(spec,general ? ("gmsh","params") : ("generator","params"),"mesh")
        p=getreq(spec,"params","mesh");p isa AbstractDict || perr("mesh.params must be an object")
        check_keys(p,("openings","halfspace","a","d","top","Lx","Ly","Lpml","Npml","hmax","drainage_refinement"),"mesh.params")
        kwargs=Dict{Symbol,Any}()
        for (k,v) in p
            k in ("openings","halfspace") && continue
            kwargs[Symbol(k)]=k in ("Npml","drainage_refinement") ? int(p,k,"mesh.params";positive=true) : num(p,k,"mesh.params";positive=true)
        end
        halfspace=bool(p,"halfspace","mesh.params");kwargs[:halfspace]=halfspace
        openings=[]
        for (i,o) in enumerate(get(p,"openings",[]))
            w="mesh.params.openings[$i]"
            check_keys(o,("center","shape","R","aspect","tl","Nth","Nl","Ls","dr_wall","growth","slip","radial_refinement","fillet","profile"),w)
            center=getreq(o,"center",w)
            center isa AbstractVector && length(center)==2 && all(x->isnum(x)&&isfinite(x),center) || perr(w,".center must be two finite coordinates")
            kw=Dict{Symbol,Any}(:center=>Tuple(Float64.(center)),:shape=>Symbol(str(o,"shape",w;default="circle",options=("circle","rectangle","rounded_rectangle","superellipse4","smooth_rectangle","ellipse","horseshoe"))))
            for (k,v) in o
                k in ("center","shape") && continue
                if k=="profile"
                    v isa AbstractDict || perr(w,".profile must be an object")
                    check_keys(v,("depth","Ri","rc","Rw"),w*".profile")
                    kw[:profile]=Dict(kk=>(vv===nothing ? nothing : num(v,kk,w*".profile";positive=true)) for (kk,vv) in v);continue
                end
                kw[Symbol(k)]=k=="slip" ? bool(o,k,w) :
                    k=="radial_refinement" && v=="auto" ? :auto :
                    k in ("Nth","Nl","radial_refinement") ? int(o,k,w;positive=true) : num(o,k,w)
            end
            general && get(kw,:radial_refinement,1)!=1 && perr(w,".radial_refinement applies to opening_mesh only; imported meshes already contain their discretization")
            general && (kw[:radial_refinement]=1)
            push!(openings,opening_spec((;kw...)))
        end
        kwargs[:openings]=openings
        lin===nothing && any(o->o.tl>0,openings) && perr("Lined opening needs assign.liner")
        lin!==nothing && !any(o->o.tl>0,openings) && perr("Liner material assigned without a liner")
        if general
            haskey(p,"drainage_refinement") && perr("drainage_refinement applies only to generated opening meshes")
            file=str(spec,"gmsh","mesh");path=abspath(joinpath(basedir,file));isfile(path) || perr("Gmsh file does not exist: ",path)
            # Region names must be explicit; no geometry fallback is accepted.
            rd=get(d,"regions",Dict(k=>k for k in ("interior","layer","exterior","pml")))
            check_keys(rd,("interior","layer","exterior","pml"),"regions")
            length(unique(values(rd)))==4 || perr("Computational region groups must be distinct")
            Set(keys(rd))==Set(("interior","layer","exterior","pml")) || perr("All four computational regions must be declared")
            all(v->v isa String,values(rd)) || perr("Region values must be physical-group names")
            canonical=vcat([(string("wall_",i),1) for i in eachindex(openings)],[(string("liner_inner_",i),2) for i in eachindex(openings) if openings[i].tl>0])
            mesh=read_gmsh(path;geometry=:general,halfspace,canonical,materials=lin===nothing ? Dict("soil"=>1) : Dict("soil"=>1,"liner"=>2),regions=Dict(v=>Symbol(k) for (k,v) in rd))
            size(mesh.E,1)==9 || perr("Schema2 requires mixed Q9/Q1 elements")
            merge!(mesh.info,Dict(k=>v for (k,v) in kwargs if k!==:openings));mesh.info[:openings]=openings
            mesh.info[:liner_elements]=[o.shape in (:ellipse,:horseshoe) ? general_liner_elements(mesh,o) : findall(e->mesh.mat[e]==2 && maximum(abs.(mesh.X[1,mesh.E[:,e]].-o.center[1]))<=o.R*1.01 && maximum(abs.(mesh.X[2,mesh.E[:,e]].-o.center[2]))<=o.R*o.aspect*1.01,axes(mesh.E,2)) for o in openings]
            d["mesh"]["gmsh"]=path
            for (i,o) in enumerate(openings)
                wall=get(mesh.sets,Symbol("wall_",i),Int[]);!isempty(wall) || perr("Missing wall_",i)
                if o.tl>0
                    lo=get(mesh.sets,Symbol("liner_outer_",i),Int[]);!isempty(lo) || perr("Missing liner_outer_",i)
                    o.slip || Set(wall)==Set(lo) || perr("Bonded interface nodes are not shared")
                end
            end
        else
            any(o->o.shape in (:superellipse4,:smooth_rectangle,:ellipse,:horseshoe),openings) &&
                perr("ellipse, horseshoe and smooth shapes need a Gmsh mesh (mesh.gmsh); the generator opening_mesh provides ",
                     "circle, rectangle and rounded_rectangle (see examples/03_shapes/make_horseshoe_mesh.jl)")
            kwargs[:hydraulics]=design_hydraulics
            mesh=opening_mesh(;kwargs...)
        end
    elseif generator=="tunnel_mesh"
        parsed=parse_mesh(spec,"mesh");mesh=tunnel_mesh(;parsed.params...)
        o=opening_spec((;center=(0.,mesh.info[:yc]),R=mesh.info[:R],tl=mesh.info[:tl],Nth=mesh.info[:Nth],Nl=get(parsed.params,:Nl,4)))
        mesh.info[:openings]=[o];mesh.info[:liner_elements]=[findall(==(2),mesh.mat)];mesh.info[:halfspace]=true
        for name in (:wall,:liner_inner,:liner_outer);mesh.sets[Symbol(name,"_1")]=mesh.sets[name];end
        halfspace=true
    else
        perr("Schema2 mesh must use opening_mesh, tunnel_mesh or gmsh")
    end
    bcs=getreq(d,"bcs","problem");bcs isa AbstractVector || perr("bcs must be a list")
    hydraulics=Dict{Symbol,Symbol}();leakance=Dict{Symbol,Float64}();outer=0
    for b in bcs
        isleaky=get(b,"type",nothing)=="leaky"
        isleaky || check_keys(b,("type","set"),"boundary")
        ty=Symbol(str(b,"type","boundary";options=("dirichlet","sealed","drained","leaky")));set=Symbol(str(b,"set","boundary"))
        haskey(mesh.sets,set) || perr("Unknown boundary set ",set)
        if ty===:dirichlet
            set===:outer || perr("Only zero outer U/W constraints supported");outer+=1
        else
            haskey(hydraulics,set) && perr("Duplicate hydraulic set ",set);hydraulics[set]=ty
            isleaky && (leakance[set]=parse_leakance(b,"boundary"))
        end
    end
    !isempty(leakance) && !(soil isa Biot && !pressure_free(soil)) && perr("A leaky wall needs a Biot soil with finite M")
    # Distinct names may alias the same edges (e.g. wall and wall_1): reject overlaps on owning soil edges.
    try
        check_hydraulic_overlap(mesh,hydraulics)
    catch e
        e isa ArgumentError ? perr(e.msg) : rethrow()
    end
    outer==1 || perr("Exactly one outer constraint is required")
    soil isa Biot && !pressure_free(soil) && halfspace && !haskey(hydraulics,:surface) && perr("Half-space requires surface hydraulics")
    soil isa Biot && !pressure_free(soil) && !isempty(mesh.sets[:wall]) && !haskey(hydraulics,:wall) && !all(haskey(hydraulics,Symbol("wall_",i)) for i in eachindex(mesh.info[:openings])) && perr("Every wall needs an explicit hydraulic condition")
    analysis=parse_analysis(getreq(d,"analysis","problem"),"analysis")
    analysis.key in (:omega,:f) || perr("Schema2 currently requires omega or f, avoiding ambiguous multi-mode wavelength")
    omega=analysis.key===:f ? 2pi*analysis.value : analysis.value
    ld=getreq(d,"loading","problem");check_keys(ld,("type","incident"),"loading");str(ld,"type","loading";options=("drm",))
    v=getreq(ld,"incident","loading");check_keys(v,("type","mode","direction","amplitude","hydraulic","angle_deg","slowness"),"loading.incident")
    ty=str(v,"type","loading.incident";options=("body","vertical_body","oblique_body","rayleigh"))
    ty=="oblique_body" || (!haskey(v,"angle_deg") && !haskey(v,"slowness")) || perr("angle_deg/slowness apply only to oblique_body");amp=cplx_in(get(v,"amplitude",1.),"amplitude")
    hyd=Symbol(get(v,"hydraulic","sealed"));hyd in (:sealed,:drained) || perr("Invalid incident hydraulics")
    mode=Symbol(get(v,"mode","fastP"));direction=get(v,"direction",[0.,1.])
    if ty=="rayleigh"
        !haskey(v,"mode") && !haskey(v,"direction") || perr("Rayleigh input does not accept a body mode/direction")
        halfspace || perr("Rayleigh input requires a half-space");inc=rayleigh(soil,omega;hydraulic=hyd,ux0=amp)
    elseif ty=="oblique_body"
        haskey(v,"direction") && perr("oblique_body takes angle_deg (from the upward vertical), not direction")
        halfspace || perr("Reflected field requires a half-space")
        ang=num(v,"angle_deg","loading.incident";default=0.,nonneg=true);ang<90 || perr("angle_deg must be in [0,90)")
        sl=Symbol(get(v,"slowness","homogeneous"));sl in (:homogeneous,:real) || perr("slowness must be homogeneous or real")
        inc=oblique_body(soil,omega;kind=mode,angle=deg2rad(ang),hydraulic=hyd,amplitude=amp,slowness=sl)
    elseif ty=="vertical_body"
        direction==[0.,1.] || perr("vertical_body direction must be [0,1]; oblique reflection is unsupported")
        halfspace || perr("Reflected field requires a half-space");inc=vertical_body(soil,omega;kind=mode,hydraulic=hyd,amplitude=amp)
    else
        halfspace && perr("Half-space body input requires vertical_body, including reflected waves")
        inc=plane_body(soil,omega;kind=mode,direction,amplitude=amp)
    end
    halfspace && get(hydraulics,:surface,hyd)!==hyd && perr("Incident and modeled surface hydraulics must match")
    pm=getreq(d,"pml","problem");check_keys(pm,("attenuation","reach","order"),"pml")
    attenuation=num(pm,"attenuation","pml";default=10.,positive=true);reach=num(pm,"reach","pml";default=30.,nonneg=true);order=int(pm,"order","pml";default=2,positive=true)
    info=mesh.info
    for k in (:Lx,:Ly,:Lpml);haskey(info,k) && info[k]!==nothing || perr("Mesh requires PML box metadata ",k);end
    pml_reach=reach
    if ty=="rayleigh" && !isempty(info[:openings])
        radius=maximum(max(o.R,o.R*o.aspect) for o in info[:openings])
        pml_reach=rayleigh_pml_policy(real(inc.k),radius;reach).applied_reach
    end
    pml=design_body_pml(soil,omega;x0=info[:Lx],y0=-info[:Ly],L=info[:Lpml],ytop=halfspace ? Inf : info[:Ly],attenuation,reach=pml_reach,order)
    solver=parse_solver(get(d,"solver",nothing),"solver");solver.wall_constraint===:nodal || perr("General geometry currently uses averaged nodal normals")
    validate_geometry_tags(mesh)
    outputs=haskey(d,"outputs") ? [parse_output(o,i,lin!==nothing) for (i,o) in enumerate(d["outputs"])] : default_outputs(lin!==nothing)
    for (i,o) in enumerate(outputs)
        if o.type===:wall
            explicit=haskey(d,"outputs") && get(d["outputs"][i],"recovered",false)
            explicit && perr("Schema2 wall output is native; recovered wall fields are unsupported")
            o.options["recovered"]=false
        end
    end
    all(o->o.type in (:wall,:liner,:vtu,:summary),outputs) || perr("Schema2 supports wall, liner, summary and VTU outputs")
    any(o->o.type===:vtu && (get(o.options,"phases",0)>0 || any(f->!(f in ("U","W","p")),get(o.options,"fields",["U","W","p"]))),outputs) && perr("Schema2 VTU supports complex U/W/p only, no phase snapshots or recovered fields")
    GeometryProblem(d,mesh,soil,lin,omega,inc,pml,hydraulics,leakance,solver,outputs,get(d,"meta",Dict{String,Any}()))
end

"Lining elements of a general-shape opening: material 2 with every node within the lining band of its exact wall."
function general_liner_elements(mesh,o)
    path=opening_path(o);tol=1e-6*path.L
    findall(e->mesh.mat[e]==2 && all(k->(q=path_project(path,mesh.X[:,k]);-o.tl-tol<=q.d<=tol),mesh.E[:,e]),axes(mesh.E,2))
end

struct GeometrySolution
    problem::GeometryProblem
    raw::NamedTuple
    mesh::Mesh
    dm::DofMap
    inc::Any
    omega::Float64
    timings::NamedTuple
end
function solve(p::GeometryProblem;verbose=false,max_backward_error::Real=DEFAULT_MAX_BACKWARD_ERROR)
    t=time();r=run_geometry(;soil=p.soil,liner=p.liner,omega=p.omega,inc=p.inc,mesh=p.mesh,pml=p.pml,hydraulics=p.hydraulics,leakance=p.leakance,ps=p.solver.pressure_scale=="G" ? p.soil.G : p.solver.pressure_scale,nq=p.solver.nq,backend=p.solver.backend,verbose,max_backward_error)
    GeometrySolution(p,r,r.mesh,r.dm,p.inc,p.omega,(;incident=0.,r.times...,total=time()-t))
end
validate_problem(p::GeometryProblem)=Dict("ok"=>true,"schema"=>"porowave-problem/2","elements"=>size(p.mesh.E,2),"nodes"=>size(p.mesh.X,2),"omega"=>p.omega,"halfspace"=>p.mesh.info[:halfspace],"normals"=>"averaged owning-soil element normals at corners")
Base.Dict(p::GeometryProblem)=p.definition
to_json(p::GeometryProblem;pretty=true)=pretty ? sprint(io->JSON3.pretty(io,JSON3.write(p.definition))) : JSON3.write(p.definition)
write_problem(path::AbstractString,p::GeometryProblem)=open(io->print(io,to_json(p)),path,"w")
summary_dict(s::GeometrySolution)=merge(validate_problem(s.problem),Dict("dofs"=>s.dm.n,"reduced_dofs"=>s.raw.ndof,"timings"=>s.timings,"free_residual"=>s.raw.free_residual,"linear_solve"=>s.raw.linear_solve,"pressure_definition"=>"Native Q1 total pressure; no recovery","pml_design"=>"Longest finite propagating Biot wavelength","opening_count"=>length(s.raw.observations),"source_provenance"=>source_provenance(s)))
function check_output_targets(p::GeometryProblem,dir::AbstractString;phases=nothing,vtu=true)
    phases===nothing || phases==0 || perr("General geometry phase output is not supported")
    names=vcat(["summary.json","problem.json"],[o.file for o in p.outputs if o.file!="summary.json"])
    length(unique(names))==length(names) || perr("Output filename collision")
    any(n->ispath(joinpath(dir,n))||islink(joinpath(dir,n)),names) && perr("Output exists; use a fresh directory")
    names
end
function write_outputs(s::GeometrySolution,dir::AbstractString;phases=nothing,vtu=true)
    check_output_targets(s.problem,dir;phases,vtu);mkpath(dir);written=Tuple{String,String}[]
    for o in s.problem.outputs
        path=joinpath(dir,o.file)
        if o.type in (:wall,:liner)
            observations=o.type===:wall ? [(;shape=q.shape,center=q.center,wall=q.wall,trace=q.trace) for q in s.raw.observations] : [(;shape=q.shape,center=q.center,liner=q.liner,liner_observer=q.liner_observer) for q in s.raw.observations]
            write_json(path,Dict("schema"=>"porowave-geometry-output/1","openings"=>observations,"scope"=>"Native Q1 total pressure and one-sided boundary stresses; rectangular normal-section forces exclude corner junctions, whose stresses remain in wall traces"))
        elseif o.type===:vtu
            vtu || continue
            write_vtu(path,s;fields=Symbol.(get(o.options,"fields",["U","W","p"])),total=get(o.options,"total",true))
        elseif o.type===:summary
            write_json(path,summary_dict(s))
        else
            perr("Unsupported schema2 output: ",o.type)
        end
        push!(written,(string(o.type),path))
    end
    write_json(joinpath(dir,"summary.json"),summary_dict(s));write_problem(joinpath(dir,"problem.json"),s.problem)
    written
end
function write_vtu(path::AbstractString,s::GeometrySolution;fields=(:U,:W,:p),total=true)
    r=s.raw;nn=size(r.mesh.X,2);U=zeros(ComplexF64,2,nn);W=copy(U);p=zeros(ComplexF64,1,nn);counts=zeros(Int,nn)
    for k in 1:nn
        U[:,k]=r.x[r.dm.U[:,k]]
        r.dm.W[1,k]>0 && (W[:,k]=r.x[r.dm.W[:,k]])
    end
    for e in axes(r.mesh.E,2)
        r.mesh.mat[e]==1 || continue
        for (j,k) in enumerate(r.mesh.E[:,e])
            f=point_fields(r.mesh.X[:,r.mesh.E[:,e]],r.mats[1],local_solution(r.dm,r.mesh,r.x,e,r.mats[1]),REF_XI[j],REF_ETA[j];ps=r.ps)
            p[1,k]+=f.p;counts[k]+=1
        end
    end
    for k in 1:nn;counts[k]>0 && (p[1,k]/=counts[k]);end
    if total
        for k in 1:nn
            r.inint[k] && continue
            f=field(s.inc,r.mesh.X[:,k]...);U[:,k]+=f.U;W[:,k]+=f.W;p[1,k]+=f.p
        end
    end
    data=Pair{String,Any}[];values=Dict(:U=>U,:W=>W,:p=>p)
    for f in fields
        haskey(values,f) || perr("Unsupported geometry VTU field")
        push!(data,string(f,"_real")=>real.(values[f]),string(f,"_imag")=>imag.(values[f]))
    end
    write_vtu_file(path,r.mesh.X,r.mesh.E;pointdata=data,celldata=mesh_celldata(r.mesh))
end

function source_provenance(s::GeometrySolution)
    root=normpath(joinpath(@__DIR__,"..",".."));hashes=Dict{String,String}()
    for (dir,_,files) in walkdir(joinpath(root,"src")),name in files
        endswith(name,".jl") || continue
        p=joinpath(dir,name);hashes[relpath(p,root)]=bytes2hex(sha256(read(p)))
    end
    for name in ("Project.toml","Manifest.toml");hashes[name]=bytes2hex(sha256(read(joinpath(root,name))));end
    meshfile=get(s.problem.definition["mesh"],"gmsh",nothing)
    Dict("files_sha256"=>hashes,"mesh_sha256"=>meshfile===nothing ? nothing : bytes2hex(sha256(read(meshfile))),"scope"=>"Loaded source/dependency and imported-mesh byte identity")
end
