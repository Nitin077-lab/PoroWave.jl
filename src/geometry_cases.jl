# General boundary constraints are built from owning-element edge geometry.
# Corners use normalized sums of incident edge normals; per-edge observations
# retain the two one-sided stresses rather than inventing a unique corner stress.
function geometry_boundary_trace(mesh,dm,mats,x,set;ps=1.,mat=1)
    rows=[]
    for (e,edge) in edge_elements(mesh,set;mat)
        nodes=mesh.E[:,e];Xe=mesh.X[:,nodes];m=mats[mat];ue=local_solution(dm,mesh,x,e,m)
        for z in (-1.,0.,1.)
            xi,eta=edge==1 ? (z,-1.) : edge==2 ? (1.,z) : edge==3 ? (-z,1.) : (-1.,-z)
            f=point_fields(Xe,m,ue,xi,eta;ps);n=edge_normal(mesh,e,edge,z);t=(-n[2],n[1])
            stress=[f.st[1] f.st[3];f.st[3] f.st[2]]
            push!(rows,(;element=e,edge,z,x=f.x,y=f.y,U=f.U,W=f.W,p=f.p,normal=n,
                normal_stress=sum(n.*(stress*collect(n))),tangential_stress=sum(t.*(stress*collect(t))),
                shear=sum(t.*(stress*collect(n))),relative_normal=sum((f.W-f.U).*n)))
        end
    end
    rows
end

function opening_observations(mesh,dm,mats,x;ps=1.,section_method=:physical)
    section_method in (:physical,:legacy,:curved_beam) || throw(ArgumentError("Unknown liner section method"))
    out=[]
    for (i,o) in enumerate(get(mesh.info,:openings,[]))
        set=Symbol("wall_",i);trace=geometry_boundary_trace(mesh,dm,mats,x,set;ps)
        if o.shape in (:ellipse,:horseshoe) || section_method===:curved_beam
            # General shapes: curved-beam sections along the local normal of the exact wall path,
            # wall and intrados samples and chord convergence (src/post/curved_beam.jl).
            general=general_lining_observations(mesh,dm,mats,x,i;ps)
            push!(out,(;shape=o.shape,center=o.center,wall=nothing,liner=general.beam,general,trace,liner_observer=o.tl>0 ? :curved_beam_recovered : :none))
        elseif o.shape===:circle
            # Keep the established circular observer exactly, with a translated
            # coordinate view and other liners excluded from the mat2 observer.
            X=mesh.X.-collect(o.center);mat=copy(mesh.mat)
            keep=Set(mesh.info[:liner_elements][i]);for e in eachindex(mat);mat[e]==2 && !(e in keep) && (mat[e]=3);end
            sets=copy(mesh.sets);sets[:wall]=mesh.sets[set];info=copy(mesh.info);info[:yc]=0.
            viewmesh=Mesh(X,mesh.E,mat,mesh.region,sets,info)
            wall=wall_fields(viewmesh,dm,mats,x;ps)
            # The ring-resultant observer requires a structured polar liner map
            # (check_polar_liner_map). An imported liner violating it uses the
            # physical normal-section observer instead (default :physical), or is
            # rejected when the legacy observer was requested explicitly.
            polar=o.tl>0 ? check_polar_liner_map(viewmesh;center=(0.,0.)) : nothing
            if o.tl>0 && !polar.ok
                section_method===:physical || throw(ArgumentError("Opening $i: circular liner mesh violates the polar-map contract of the ring-resultant observer ($(polar)); use section_method=:physical"))
                push!(out,(;shape=o.shape,center=o.center,wall,liner=physical_liner_sections(mesh,dm,mats,x,i),trace,liner_observer=:physical_sections_polar_contract_failed))
            else
                liner=o.tl>0 ? ring_resultants(viewmesh,dm,mats,x) : nothing
                push!(out,(;shape=o.shape,center=o.center,wall,liner,trace,liner_observer=o.tl>0 ? :ring_resultants : :none))
            end
        elseif section_method===:physical
            push!(out,(;shape=o.shape,center=o.center,wall=nothing,liner=physical_liner_sections(mesh,dm,mats,x,i),trace,liner_observer=:physical_sections))
        elseif o.shape===:rounded_rectangle
            push!(out,(;shape=o.shape,center=o.center,wall=nothing,liner=structured_liner_sections(mesh,dm,mats,x,i),trace,liner_observer=:structured_sections))
        else
            push!(out,(;shape=o.shape,center=o.center,wall=nothing,liner=rectangular_sections(mesh,dm,mats,x,i),trace,liner_observer=:rectangular_sections))
        end
    end
    out
end

"""
    check_hydraulic_overlap(mesh, hydraulics)

Resolve every hydraulic assignment onto its owning soil-element edges (material 1) and reject any edge
assigned by more than one set, e.g. the aggregate `wall` together with an alias such as `wall_1`, even
with the same condition (two Robin terms would double the impedance; an impermeable and a free-draining
alias would impose both conditions). Sets meeting only at a node (a corner) are allowed: each edge keeps
exactly one condition and the shared node receives the condition of each adjoining edge, as before.
There is no override precedence; an overlap is an input error (`ArgumentError`).
"""
function check_hydraulic_overlap(mesh, hydraulics)
    owner=Dict{Tuple{Int,Int},Symbol}()
    for set in sort!(collect(keys(hydraulics)))
        haskey(mesh.sets,set) || continue
        isempty(mesh.sets[set]) && continue
        for edge in edge_elements(mesh,set;mat=1)
            prior=get(owner,edge,nothing)
            prior===nothing || throw(ArgumentError("Hydraulic sets $prior and $set assign the same soil edge (element $(edge[1]), local edge $(edge[2])); give each boundary edge exactly one hydraulic condition"))
            owner[edge]=set
        end
    end
    nothing
end

"""Solve a tagged general mesh. Hydraulic BCs map arbitrary edge-set names to sealed/drained/leaky;
overlapping assignments are rejected (`check_hydraulic_overlap`). The incident provider must satisfy
`check_incident_compatibility`. Opt-in `refine` = maximum accepted iterative-refinement steps (default 1,
the historical value). The final linear solution must pass the `solve_constrained` acceptance (finite,
componentwise backward error <= `max_backward_error`, default 1e-9); the measured values are returned in
`linear_solve`."""
function run_geometry(;soil,liner=nothing,omega,inc,mesh,pml,hydraulics=Dict(:wall=>:sealed,:surface=>:sealed),ps=soil.G,nq=3,verbose=false,solve=true,observe=true,backend=:umfpack,diagnostics=nothing,leakance=Dict{Symbol,Float64}(),refine::Int=1,max_backward_error::Real=DEFAULT_MAX_BACKWARD_ERROR,interface_stiffness=nothing)
    isfinite(omega) && omega>0 && isfinite(ps) && ps>0 || throw(ArgumentError("Invalid frequency/pressure scale"))
    check_max_backward_error(max_backward_error)
    porous=soil isa Biot && !pressure_free(soil)
    surface=porous && haskey(hydraulics,:surface) && !isempty(get(mesh.sets,:surface,Int[])) ? hydraulics[:surface] : nothing
    check_incident_compatibility(inc,soil,omega;surface)
    mats=liner===nothing ? Any[soil] : Any[soil,liner]
    maximum(mesh.mat)<=length(mats) || throw(ArgumentError("Missing assigned material"))
    all(r->r in (:interior,:layer,:exterior,:pml),mesh.region) || throw(ArgumentError("Unknown computational region"))
    !isempty(mesh.sets[:outer]) || throw(ArgumentError("Outer boundary is required"))
    for set in keys(hydraulics);haskey(mesh.sets,set) || throw(ArgumentError("Missing hydraulic edge set $set"));end
    check_hydraulic_overlap(mesh,hydraulics)
    t0=time();dm=build_dofs(mesh,mats);c=Constraints()
    for k in mesh.sets[:outer];fixnode!(c,dm,k);end
    # Opt-in leaky (Robin) edge sets: hydraulics[set] = :leaky with leakance[set] = k_l/t_l [1/s].
    leaky=Symbol[set for (set,hyd) in hydraulics if hyd===:leaky]
    Set(keys(leakance))==Set(leaky) || throw(ArgumentError("leakance must be given exactly for the leaky hydraulic sets"))
    foreach(check_leakance,values(leakance))
    !isempty(leaky) && !(soil isa Biot && !pressure_free(soil)) && throw(ArgumentError("Leaky wall needs a Biot soil with finite M"))
    for (set,hyd) in hydraulics
        hyd in (:sealed,:drained,:leaky) || throw(ArgumentError("Unknown hydraulic boundary"))
        haskey(mesh.sets,set) || throw(ArgumentError("Missing hydraulic edge set $set"))
        soil isa Biot && !pressure_free(soil) || continue
        isempty(mesh.sets[set]) && continue
        hyd===:leaky && continue
        if hyd===:sealed
            normals=nodal_normals(mesh,set;mat=1)
            Set(keys(normals))==Set(mesh.sets[set]) || throw(ArgumentError("Hydraulic set includes non-edge nodes"))
            for (k,n) in normals;seal!(c,k,n...);end
        else
            for k in mesh.sets[set];fix!(c,dm.P[k]);end
        end
    end
    # Opt-in (Dec 2026) ground-liner interface of finite stiffness on slip-topology openings: interface_stiffness =
    # (k_n, k_s) [Pa/m] (interface_springs.jl); k_n = Inf keeps the nodal normal tie and adds the tangential spring only.
    if interface_stiffness!==nothing
        check_interface_stiffness(interface_stiffness)
        ops_=get(mesh.info,:openings,[])
        liner!==nothing && length(ops_)==1 && only(ops_).slip && only(ops_).tl>0 ||
            throw(ArgumentError("interface_stiffness needs one lined opening meshed with the slip topology (slip = true)"))
    end
    for (i,o) in enumerate(get(mesh.info,:openings,[]))
        o.slip || continue
        interface_stiffness===nothing || rigid_normal(interface_stiffness) || continue
        ks=mesh.sets[Symbol("wall_",i)];kl=mesh.sets[Symbol("liner_outer_",i)]
        length(ks)==length(kl)>0 || throw(ArgumentError("Slip interface pairs are missing"))
        normals=nodal_normals(mesh,Symbol("wall_",i);mat=1)
        for (s,l) in zip(ks,kl)
            norm(mesh.X[:,s]-mesh.X[:,l])<1e-12*o.R || throw(ArgumentError("Slip nodes do not coincide"))
            slip!(c,l,s,normals[s]...)
        end
    end
    T,g=transformation(dm,c);f,inint=drm_force(mesh,dm,mats,omega,inc;ps,nq)
    solve || return (;mesh,dm,mats,T,g,f,inint,ps,constraints=c)
    t1=time();A=assemble(mesh,dm,mats,omega;pml,ps,nq)
    for set in sort(leaky);isempty(mesh.sets[set]) || (A+=leaky_wall_matrix(mesh,dm,mats,omega,set,leakance[set]));end
    interface_stiffness===nothing || (A+=interface_spring_part(mesh,dm,interface_stiffness))
    sdiag=diagnostics===nothing ? Dict{String,Any}() : diagnostics
    t2=time();x,ndof=solve_constrained(A,f,T,g;backend,diagnostics=sdiag,refine,matrix_symmetry=relative_inertia(soil) ? :symmetric : :general,max_backward_error);t3=time()
    linear_solve=linear_solve_record(sdiag)
    free_residual=norm(transpose(T)*(A*x-f))/max(norm(transpose(T)*f),floatmin(Float64))
    # Imported meshes can require a separately verified physical-section
    # observer. Allow retaining the solution before that observer runs; never
    # substitute an empty result for a failed requested observation.
    observations=observe ? opening_observations(mesh,dm,mats,x;ps) : nothing
    verbose && @printf("Geometry solve: %d elements,%d reduced DOFs,%.3fs\n",size(mesh.E,2),ndof,t3-t0)
    (;mesh,dm,mats,T,g,f,inint,ps,x,ndof,constraints=c,observations,free_residual,
       times=(setup=t1-t0,assemble=t2-t1,solve=t3-t2),linear_solve)
end

"Classification witness: all nine interior-element nodes, pressure only on Q1 corners."
function drm_classification(mesh,dm)
    inner=falses(size(mesh.X,2))
    for e in axes(mesh.E,2);mesh.region[e]===:interior && (inner[mesh.E[:,e]].=true);end
    interfaces=Tuple{Int,Int}[];table=edge_table(mesh.E)
    for owners in values(table)
        length(owners)==2 || continue
        (a,_),(b,_)=owners
        if Set((mesh.region[a],mesh.region[b]))==Set((:interior,:layer))
            e,j=mesh.region[a]===:interior ? owners[1] : owners[2]
            push!(interfaces,(e,j))
        end
    end
    boundary=unique([k for (e,j) in interfaces for k in edge_nodes(mesh,e,j)])
    (;inner,boundary,interfaces,all_boundary_inner=all(inner[boundary]),
       pressure_inner=[dm.P[k] for k in boundary if dm.P[k]>0],
       midside_count=count(k->dm.P[k]==0,boundary))
end

"Validate geometry/region alignment and explicitly tagged boundary coverage before assembly."
function validate_geometry_tags(mesh)
    info=mesh.info;halfspace=info[:halfspace]
    all(haskey(info,k) && isfinite(info[k]) && info[k]>0 for k in (:a,:d,:Lx,:Ly,:Lpml)) || throw(ArgumentError("Missing positive box metadata"))
    inner=falses(size(mesh.X,2))
    for e in axes(mesh.E,2)
        X=mesh.X[:,mesh.E[:,e]];x=sum(X[1,1:4])/4;y=sum(X[2,1:4])/4;r=mesh.region[e]
        ispml=abs(x)>info[:Lx] || y< -info[:Ly] || (!halfspace && y>info[:Ly])
        ispml==(r===:pml) || throw(ArgumentError("PML physical tags disagree with box at element $e"))
        if r===:interior
            abs(x)<info[:a] && y> -info[:d] && (halfspace || y<info[:top]) || throw(ArgumentError("Interior tag outside DRM box"))
            inner[mesh.E[:,e]].=true
        end
        mesh.mat[e]==2 && r!==:interior && throw(ArgumentError("Liner must lie within DRM interior"))
    end
    for e in axes(mesh.E,2)
        r=mesh.region[e]
        r===:layer && !(any(inner[mesh.E[:,e]]) && any(.!inner[mesh.E[:,e]])) && throw(ArgumentError("DRM layer must join total and scattered DOFs"))
        r===:exterior && any(inner[mesh.E[:,e]]) && throw(ArgumentError("Exterior bypasses DRM layer"))
    end
    allowed=Set(vcat(mesh.sets[:outer],mesh.sets[:surface],mesh.sets[:liner_inner],isempty(mesh.sets[:liner_inner]) ? mesh.sets[:wall] : Int[]))
    interface_allowed=Set(vcat(mesh.sets[:wall],mesh.sets[:liner_outer]))
    for owners in values(edge_table(mesh.E))
        length(owners)<=2 || throw(ArgumentError("Nonmanifold element edge"))
        if length(owners)==2
            (a,i),(b,j)=owners
            edge_nodes(mesh,a,i)[3]==edge_nodes(mesh,b,j)[3] || throw(ArgumentError("Shared edge has different midside nodes"))
        end
        if length(owners)==1
            e,j=only(owners);nodes=edge_nodes(mesh,e,j)
            # Slip walls consist of two coincident but topologically separate edges.
            all(in(allowed),nodes) || all(in(interface_allowed),nodes) || throw(ArgumentError("Untagged external edge"))
        end
    end
    true
end
