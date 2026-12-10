# Conforming Q9 block mesh with one or more circular or rectangular openings.
# Exterior blocks are tensor-product; each opening has its own graded local patch.
# Region tags, not geometric guesses in the solver, determine the DRM partition.
function opening_spec(o)
    center=Tuple(Float64.(get(o,:center,(0.,0.))));shape=get(o,:shape,:circle)
    R=Float64(get(o,:R,1.));aspect=Float64(get(o,:aspect,1.));tl=Float64(get(o,:tl,0.))
    fillet=Float64(get(o,:fillet,0.))
    Nth=Int(get(o,:Nth,64));Nl=Int(get(o,:Nl,4));Ls=Float64(get(o,:Ls,1.8R*max(1.,aspect)))
    radial_refinement=get(o,:radial_refinement,:auto)
    radial_refinement=="auto" && (radial_refinement=:auto)
    (radial_refinement===:auto || (radial_refinement isa Integer && !(radial_refinement isa Bool) && 1<=radial_refinement<=8)) ||
        throw(ArgumentError("Soil radial_refinement must be auto or an integer from1to8"))
    # A normalized opening carries `dr`; raw input carries `dr_wall`. Keep
    # normalization idempotent so the problem-file path cannot lose spacing.
    dr=Float64(get(o,:dr_wall,get(o,:dr,R/80)));growth=Float64(get(o,:growth,1.2));slip=get(o,:slip,false)
    dr_base=Float64(haskey(o,:dr_wall) ? o.dr_wall : get(o,:dr_base,dr))
    shape in (:ellipse,:horseshoe) && return general_opening_spec(o,center,shape,R,aspect,tl,fillet,Nth,Nl,Ls,dr,dr_base,growth,slip,radial_refinement)
    length(center)==2 && all(isfinite,(center...,R,aspect,tl,Ls,dr,growth,fillet)) && shape in (:circle,:rectangle,:rounded_rectangle,:superellipse4,:smooth_rectangle) && R>0 && aspect>0 && 0<=tl<min(R,R*aspect) && Nth>=8 && Nth%4==0 && Nl>0 && Ls>max(R,R*aspect) && dr>0 && growth>1 || throw(ArgumentError("Invalid opening geometry/mesh rule"))
    shape===:rounded_rectangle && !(tl<fillet<min(R,R*aspect) && Nth>=16 && Nth%16==0) && throw(ArgumentError("Rounded rectangle requires tl<fillet<min(halfwidths), Nth divisible by16"))
    !(shape in (:rounded_rectangle,:smooth_rectangle)) && fillet!=0 && throw(ArgumentError("fillet applies only to rounded_rectangle"))
    shape===:smooth_rectangle && !(fillet==.2 && tl<fillet && min(R,R*aspect)>.4) && throw(ArgumentError("Smooth rectangle requires radius/transition0.2m and a regular inward offset"))
    isfinite(dr_base) && dr_base>0 || throw(ArgumentError("Invalid base wall spacing"))
    (;center,shape,R,aspect,tl,Nth,Nl,Ls,dr,dr_base,growth,slip,radial_refinement,fillet)
end

"""
Openings of general shape (Gmsh meshes only): `:ellipse` (semi-axes R along x and R*aspect along y) and
`:horseshoe` (crown radius R about `center`, `profile` = (; depth, Ri, rc, Rw), see `horseshoe_path`). The lining
has uniform thickness tl normal to the wall; it must be thinner than the smallest radius of curvature. For the
horseshoe, `aspect` is derived: half-height/half-width of the bounding box. The spec carries `profile`.
"""
function general_opening_spec(o,center,shape,R,aspect,tl,fillet,Nth,Nl,Ls,dr,dr_base,growth,slip,radial_refinement)
    length(center)==2 && all(isfinite,(center...,R,aspect,tl,Ls,dr,growth)) && R>0 && aspect>0 && tl>=0 && Nth>=8 && Nth%4==0 && Nl>0 && dr>0 && growth>1 ||
        throw(ArgumentError("Invalid general opening geometry/mesh rule"))
    fillet==0 || throw(ArgumentError("fillet applies only to rounded_rectangle"))
    if shape===:horseshoe
        raw=get(o,:profile,nothing);raw===nothing && throw(ArgumentError("Horseshoe opening requires a profile (depth, Ri, rc, Rw)"))
        look(k)=raw isa AbstractDict ? get(raw,string(k),get(raw,k,nothing)) : get(raw,k,nothing)
        g(k)=(v=look(k);v===nothing && throw(ArgumentError("Horseshoe profile requires $k"));Float64(v))
        # Rw absent or null: straight side walls
        profile=(;depth=g(:depth),Ri=g(:Ri),rc=g(:rc),Rw=(w=look(:Rw);w===nothing ? Inf : Float64(w)))
        aspect=(R+profile.depth)/(2R)
    else
        haskey(o,:profile) && throw(ArgumentError("profile applies only to horseshoe openings"));profile=(;)
    end
    spec=(;center,shape,R,aspect,tl,Nth,Nl,Ls,dr,dr_base,growth,slip,radial_refinement,fillet,profile)
    path=opening_path(spec)
    tl<path_min_radius(path) || throw(ArgumentError("Lining thickness must be smaller than the smallest wall radius of curvature"))
    Ls>maximum(hypot(path_eval(path,s).x[1]-center[1],path_eval(path,s).x[2]-center[2]) for s in range(0,path.L;length=721)) || throw(ArgumentError("Ls must enclose the opening"))
    spec
end

"Constant-normal-thickness rounded box; arc/straight joins are element edges."
function rounded_rectangle_point(j,Nth,rx,ry,r)
    ns=Nth÷4;side,k=divrem(j,2ns);na=ns÷4
    ax,ay=isodd(side) ? (ry,rx) : (rx,ry)
    if k<=2na
        angle=-pi/4+(pi/4)*k/(2na)
        x=ax-r+r*cos(angle);y=-ay+r+r*sin(angle)
    elseif k<=2(ns-na)
        f=(k-2na)/(2(ns-2na));x=ax;y=(-ay+r)*(1-f)+(ay-r)*f
    else
        angle=(pi/4)*(k-2(ns-na))/(2na)
        x=ax-r+r*cos(angle);y=ay-r+r*sin(angle)
    end
    side==0 ? (x,y) : side==1 ? (-y,x) : side==2 ? (-x,-y) : (y,-x)
end

function opening_axis(lo,hi,special,patches,hmax)
    points=Float64[lo,hi];append!(points,special)
    for (a,b,n) in patches;append!(points,range(a,b;length=n+1));end
    points=sort(unique(points));all(x->lo<=x<=hi,points) || throw(ArgumentError("Mesh box does not enclose its required lines"))
    out=Float64[points[1]]
    for i in 1:length(points)-1
        a,b=points[i:i+1]
        n=max(1,ceil(Int,(b-a)/hmax))
        # Patch intervals already prescribe their circumferential subdivisions.
        any(p->p[1]<=a && b<=p[2],patches) && (n=1)
        append!(out,collect(range(a,b;length=n+1))[2:end])
    end
    out
end

"Nested subdivision of the existing Q9 radial map, including its midside geometry."
function opening_radial_fraction(t,n,g,factor)
    t==2n*factor && return 1.
    a=t/(2factor)
    # Reuse the old floating-point evaluation at every original half-index.
    (factor==1 || t%factor==0) && return gfrac(a,n,g)
    i=min(floor(Int,a),n-1);u=a-i
    f0=gfrac(i,n,g);fm=gfrac(i+.5,n,g);f1=i+1==n ? 1. : gfrac(i+1,n,g)
    (1-u)*(1-2u)*f0+4u*(1-u)*fm+u*(2u-1)*f1
end

"""General block mesh; full-space has a PML on all four sides, half-space surface y=0.
`ylines_extra`: optional additional horizontal element lines inside the physical box (e.g. the rows of a layered
free-field column); they must not lie strictly inside an opening patch. Empty by default (mesh unchanged)."""
function opening_mesh(;openings=[],halfspace=false,a=8.,d=8.,top=a,Lx=16.,Ly=16.,Lpml=8.,Npml=12,hmax=1.,hydraulics=Dict(),drainage_refinement=2,ylines_extra=Float64[])
    drainage_refinement isa Integer && !(drainage_refinement isa Bool) && drainage_refinement in (1,2) || throw(ArgumentError("drainage_refinement must be1or2"))
    all(v->v in (:sealed,:drained),values(hydraulics)) || throw(ArgumentError("Unknown mesh hydraulic condition"))
    os=opening_spec.(openings)
    any(o->o.shape in (:superellipse4,:smooth_rectangle,:ellipse,:horseshoe),os) && throw(ArgumentError("Smooth and general shapes require imported Gmsh meshes"))
    factors=[get(hydraulics,Symbol("wall_",i),get(hydraulics,:wall,:sealed))===:drained ? drainage_refinement : 1 for i in eachindex(os)]
    # Store the original spacing so regeneration does not repeatedly halve it.
    os=[merge(o,(;dr=o.dr_base/factors[i])) for (i,o) in enumerate(os)]
    all(isfinite,(a,d,top,Lx,Ly,Lpml,hmax)) && a>0 && d>0 && Lx>a && Ly>d && Lpml>0 && Npml>=2 && hmax>0 || throw(ArgumentError("Invalid DRM/PML box"))
    !halfspace && !(0<top<Ly) && throw(ArgumentError("Full-space DRM top must lie inside physical box"))
    for (i,o) in enumerate(os)
        cx,cy=o.center
        -a<cx-o.Ls && cx+o.Ls<a && -d<cy-o.Ls && cy+o.Ls<(halfspace ? 0 : top) || throw(ArgumentError("Opening patch must lie strictly inside DRM interior"))
        for q in os[1:i-1]
            abs(cx-q.center[1])>=o.Ls+q.Ls || abs(cy-q.center[2])>=o.Ls+q.Ls || throw(ArgumentError("Opening patches overlap"))
        end
    end
    # Explicit breakpoints keep all physical/DRM/PML interfaces on element edges.
    xp=[(o.center[1]-o.Ls,o.center[1]+o.Ls,o.Nth÷4) for o in os]
    yp=[(o.center[2]-o.Ls,o.center[2]+o.Ls,o.Nth÷4) for o in os]
    xsp=vcat([-Lx,-a,a,Lx],collect(range(-Lx-Lpml,-Lx;length=Npml+1)),collect(range(Lx,Lx+Lpml;length=Npml+1)))
    ysp=vcat([-Ly,-d],halfspace ? [0.] : [top,Ly],collect(range(-Ly-Lpml,-Ly;length=Npml+1)),halfspace ? Float64[] : collect(range(Ly,Ly+Lpml;length=Npml+1)))
    if !isempty(ylines_extra)
        ytop=halfspace ? 0. : Ly
        for y in ylines_extra
            isfinite(y) && -Ly<=y<=ytop || throw(ArgumentError("Extra mesh line outside the physical box"))
            any(p->p[1]<y<p[2],yp) && throw(ArgumentError("Extra mesh line inside an opening patch"))
            # exact duplicates are merged by opening_axis; near-duplicates would create sliver rows
            any(q->q!=y && abs(q-y)<=1e-9*max(1.,abs(y)),vcat(ysp,[p[1] for p in yp],[p[2] for p in yp])) && throw(ArgumentError("Extra mesh line nearly duplicates a required line"))
        end
        ysp=vcat(ysp,Float64.(ylines_extra))
    end
    xl=opening_axis(-Lx-Lpml,Lx+Lpml,xsp,xp,hmax);yl=opening_axis(-Ly-Lpml,halfspace ? 0. : Ly+Lpml,ysp,yp,hmax)
    XH=halfpoints(xl);YH=halfpoints(yl);nb=NodeBuilder()
    grid=[addnode!(nb,x,y) for x in XH,y in YH]
    elems=Vector{Int}[];mats=Int[];regs=Symbol[];liner_elements=Vector{Int}[]
    function region(x,y)
        abs(x)>Lx || y< -Ly || (!halfspace && y>Ly) ? :pml : abs(x)<a && y> -d && (halfspace || y<top) ? :interior : :exterior
    end
    for i in 1:length(xl)-1,j in 1:length(yl)-1
        x=(xl[i]+xl[i+1])/2;y=(yl[j]+yl[j+1])/2
        any(o->abs(x-o.center[1])<o.Ls && abs(y-o.center[2])<o.Ls,os) && continue
        push!(elems,q9_from_grid(grid,i,j));push!(mats,1);push!(regs,region(x,y))
    end
    walls=Vector{Int}[];linins=Vector{Int}[];linouts=Vector{Int}[]
    resolved_openings=NamedTuple[];radial_resolution=NamedTuple[];soil_patch_elements=Vector{Int}[]
    for (oi,o) in enumerate(os)
        cx,cy=o.center;ns=o.Nth÷4;nj=2o.Nth
        ix=findfirst(==(cx-o.Ls),XH);iy=findfirst(==(cy-o.Ls),YH)
        xx=XH[ix:ix+2ns];yy=YH[iy:iy+2ns]
        length(xx)==2ns+1 && xx[end]==cx+o.Ls && yy[end]==cy+o.Ls || error("Incompatible overlapping patch-axis subdivision; use common aligned patches")
        function perimeter(j,rx,ry)
            side,k=divrem(j,2ns);z=k/ns-1
            side==0 ? (rx,ry*z) : side==1 ? (-rx*z,ry) : side==2 ? (-rx,-ry*z) : (rx*z,-ry)
        end
        outer=NTuple{2,Float64}[];inner=NTuple{2,Float64}[];square=NTuple{2,Float64}[]
        for j in 0:nj-1
            side,k=divrem(j,2ns)
            push!(square,side==0 ? (xx[end],yy[k+1]) : side==1 ? (xx[end-k],yy[end]) : side==2 ? (xx[1],yy[end-k]) : (xx[k+1],yy[1]))
            th=-pi/4+2pi*j/nj
            v=o.shape===:circle ? (o.R*cos(th),o.R*sin(th)) : o.shape===:rounded_rectangle ? rounded_rectangle_point(j,o.Nth,o.R,o.R*o.aspect,o.fillet) : perimeter(j,o.R,o.R*o.aspect)
            vi=o.shape===:circle ? ((o.R-o.tl)*cos(th),(o.R-o.tl)*sin(th)) : o.shape===:rounded_rectangle ? rounded_rectangle_point(j,o.Nth,o.R-o.tl,o.R*o.aspect-o.tl,o.fillet-o.tl) : perimeter(j,o.R-o.tl,o.R*o.aspect-o.tl)
            push!(outer,(cx+v[1],cy+v[2]));push!(inner,(cx+vi[1],cy+vi[2]))
        end
        base_nr,gr=geometric_fit(o.Ls-max(o.R,o.R*o.aspect),o.dr,o.growth)
        design=opening_radial_design(o,outer,square,base_nr,gr,hmax/factors[oi])
        design=merge(design,(;drainage_factor=factors[oi],base_wall_step=o.dr_base,outer_hmax=hmax))
        push!(radial_resolution,design)
        o=merge(o,(;radial_refinement=design.factor));push!(resolved_openings,o)
        nr=base_nr*o.radial_refinement
        og=Matrix{Int}(undef,2nr+1,nj+1)
        for t in 0:2nr,j in 1:nj
            # Subdivide the entire original radial schedule, retaining its old
            # boundaries and midsides; reducing dr alone does not achieve this.
            # The default factor1 preserves the original coordinate arithmetic.
            f=opening_radial_fraction(t,base_nr,gr,o.radial_refinement)
            v=t==0 ? outer[j] : t==2nr ? square[j] : ((1-f)*outer[j][1]+f*square[j][1],(1-f)*outer[j][2]+f*square[j][2])
            og[t+1,j]=addnode!(nb,v...)
        end
        og[:,end]=og[:,1]
        pe=Int[]
        for i in 1:nr,j in 1:o.Nth
            push!(elems,q9_from_grid(og,i,j));push!(mats,1);push!(regs,:interior)
            push!(pe,length(elems))
        end
        push!(soil_patch_elements,pe)
        push!(walls,og[1,1:nj]);le=Int[];li=Int[];lo=Int[]
        if o.tl>0
            lg=Matrix{Int}(undef,2o.Nl+1,nj+1)
            for t in 0:2o.Nl,j in 1:nj
                f=t/(2o.Nl);v=((1-f)*inner[j][1]+f*outer[j][1],(1-f)*inner[j][2]+f*outer[j][2])
                lg[t+1,j]=t==2o.Nl ? (o.slip ? addnode_new!(nb,outer[j]...) : og[1,j]) : addnode!(nb,v...)
            end
            lg[:,end]=lg[:,1]
            for i in 1:o.Nl,j in 1:o.Nth
                push!(elems,q9_from_grid(lg,i,j));push!(mats,2);push!(regs,:interior);push!(le,length(elems))
            end
            li=lg[1,1:nj];lo=lg[end,1:nj]
        end
        push!(linins,li);push!(linouts,lo);push!(liner_elements,le)
    end
    X,E,newid=compact_nodes(nb,elems)
    innode=falses(size(X,2));for e in eachindex(regs);regs[e]===:interior && (innode[E[:,e]].=true);end
    for e in eachindex(regs);regs[e]===:exterior && any(innode[E[:,e]]) && (regs[e]=:layer);end
    sets=Dict{Symbol,Vector{Int}}(:wall=>Int[],:liner_inner=>Int[],:liner_outer=>Int[])
    for i in eachindex(os), (name,arr) in ((:wall,walls),(:liner_inner,linins),(:liner_outer,linouts))
        v=newid[arr[i]];sets[Symbol(name,"_",i)]=v;append!(sets[name],v)
    end
    sets[:surface]=halfspace ? [k for k in axes(X,2) if X[2,k]==0.] : Int[]
    sets[:outer]=[k for k in axes(X,2) if abs(X[1,k])==Lx+Lpml || X[2,k]==-Ly-Lpml || (!halfspace && X[2,k]==Ly+Lpml)]
    info=Dict{Symbol,Any}(:openings=>resolved_openings,:liner_elements=>liner_elements,
        :soil_patch_elements=>soil_patch_elements,:radial_resolution=>radial_resolution,
        :halfspace=>halfspace,:a=>a,:d=>d,:top=>top,:Lx=>Lx,:Ly=>Ly,:Lpml=>Lpml,:Npml=>Npml,:xlines=>xl,:ylines=>yl)
    if length(os)==1
        o=os[1];merge!(info,Dict(:R=>o.R,:xc=>o.center[1],:yc=>o.center[2],:h=>-o.center[2],:tl=>o.tl,:Nth=>o.Nth,:slip=>o.slip))
    end
    mesh=Mesh(X,E,mats,regs,sets,info);check_jacobians(X,E,collect(axes(E,2)));mesh
end
