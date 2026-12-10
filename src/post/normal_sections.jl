"Real roots of a quadratic edge/line intersection, with stable cancellation handling."
function section_roots(a,b,c,tol)
    if abs(a)<=tol
        abs(b)<=tol && return abs(c)<=tol ? (:coincident,Float64[]) : (:none,Float64[])
        return (:roots,[-c/b])
    end
    d=b*b-4a*c
    d< -tol*max(abs(a),abs(b),abs(c)) && return (:none,Float64[])
    s=sqrt(max(d,0.));q=-.5*(b+copysign(s,b))
    (:roots,iszero(q) ? [-b/(2a)] : [q/a,c/q])
end

function section_inverse(X,point;tol)
    xi=eta=0.
    for _ in 1:30
        N,dN=shape_q9(xi,eta);r=X*N-point;J=X*transpose(dN)
        abs(det(J))>floatmin(Float64) || return nothing
        step=J\r;xi-=step[1];eta-=step[2]
        norm(step)<1e-13 && break
    end
    N,dN=shape_q9(xi,eta)
    # Discard roots outside the reference cell before interpreting their
    # Jacobian: a polynomial extension can invert outside a valid element.
    norm(X*N-point)<=tol && max(abs(xi),abs(eta))<=1+1e-9 || return nothing
    J=X*transpose(dN)
    det(J)>0 || error("Nonpositive section Jacobian")
    # A fixed natural-coordinate allowance assigns thin-cell exterior points
    # incorrectly. Resolve boundary ambiguity in physical coordinates using
    # the SAME coordinate-roundoff tolerance as the inverse-map residual.
    # This also accommodates CAD coordinates on shared straight edges which
    # differ by sub-picometre representation noise; no geometric strip is added.
    if max(abs(xi),abs(eta))>1
        boundary,_=shape_q9(clamp(xi,-1.,1.),clamp(eta,-1.,1.))
        norm(X*boundary-point)<=tol || return nothing
    end
    (xi,eta)
end

"""
Integrate N, M and V on a physical straight section normal to a supplied
mid-surface tangent. `midpoint` is the moment origin; `normal` points toward
the soil. The section is clipped to the actual quadratic liner boundary and
split at EVERY element crossing before quadrature. No edge-cut approximation,
stress extrapolation or nodal averaging is used. Caller supplies only elements
belonging to this liner and a window longer than half its thickness.

When a section lies exactly on an inter-element edge, `trace_side=0` rejects
the ambiguous stress trace. +/-1 selects a declared one-sided tangential trace.
"""
function normal_liner_section(mesh,dm,mats,x,midpoint,normal;
        elements,window,ngp=5,trace_side=0)
    mid=Float64.(collect(midpoint));n=Float64.(collect(normal));n/=norm(n);t=[-n[2],n[1]]
    length(mid)==2 && all(isfinite,mid) && all(isfinite,n) && isfinite(window) && window>0 ||
        throw(ArgumentError("Finite midpoint, nonzero normal and positive section window required"))
    trace_side in (-1,0,1) || throw(ArgumentError("trace_side must be -1,0,1"))
    es=collect(elements);isempty(es) && error("No liner elements")
    all(e->mats[mesh.mat[e]] isa Elastic,es) || error("Section requires elastic liner elements")
    tol=256eps(Float64)*max(1.,norm(mid),window);cuts=Float64[-window,window];candidates=Int[]
    for e in es
        intersects=false
        for edge in 1:4
            ka,kb,km=edge_nodes(mesh,e,edge)
            pa=mesh.X[:,ka]-mid;pb=mesh.X[:,kb]-mid;pm=mesh.X[:,km]-mid
            # X(z) = A*z^2+B*z+C, exact for the quadratic edge.
            A=(pa+pb)/2-pm;B=(pb-pa)/2;C=pm
            kind,zs=section_roots(dot(A,t),dot(B,t),dot(C,t),tol)
            kind===:coincident && (zs=[-1.,0.,1.])
            for z in zs
                -1-1e-10<=z<=1+1e-10 || continue
                z=clamp(z,-1.,1.);s=dot(A*z*z+B*z+C,n)
                abs(s)<=window+tol || continue
                push!(cuts,clamp(s,-window,window));intersects=true
            end
        end
        intersects && push!(candidates,e)
    end
    sort!(cuts);unique_cuts=Float64[]
    for s in cuts
        (isempty(unique_cuts) || s-last(unique_cuts)>tol) && push!(unique_cuts,s)
    end
    pieces=[];gp,gw=gauss1d(ngp);thrust=moment=shear=0im
    for j in 1:length(unique_cuts)-1
        lo,hi=unique_cuts[j:j+1];point=mid+((lo+hi)/2)*n;owners=Int[]
        midpoint_owned=false
        for e in candidates
            Xe=mesh.X[:,mesh.E[:,e]]
            section_inverse(Xe,point;tol=16tol)===nothing && continue
            midpoint_owned=true
            # A roundoff-near edge is not an exact shared section. Require one
            # owner for the entire quadrature interval before selecting a trace;
            # midpoint-only tolerance can admit a physically exterior neighbour.
            all(section_inverse(Xe,mid+((lo+hi)/2+(hi-lo)*z/2)*n;tol=16tol)!==nothing for z in gp) && push!(owners,e)
        end
        if isempty(owners)
            midpoint_owned && error("No element owns the complete section interval")
            continue
        end
        if length(owners)>1
            trace_side!=0 || error("Section lies on an element interface: declare one-sided trace")
            owners=filter(e->trace_side*dot(sum(mesh.X[:,mesh.E[:,e]];dims=2)[:,1]/9-mid,t)>tol,owners)
            length(owners)==1 || error("Ambiguous/overlapping section ownership")
        end
        e=only(owners);Xe=mesh.X[:,mesh.E[:,e]];m=mats[mesh.mat[e]];ue=local_solution(dm,mesh,x,e,m)
        for (z,w) in zip(gp,gw)
            s=(lo+hi)/2+(hi-lo)*z/2;pos=mid+s*n
            loc=section_inverse(Xe,pos;tol=16tol)
            loc===nothing && error("Quadrature point left its section element: "*repr((;element=e,lo,hi,s,pos,mid,n,tol=16tol,X=vec(Xe))))
            f=point_fields(Xe,m,ue,loc...);stress=[f.st[1] f.st[3];f.st[3] f.st[2]]
            st=dot(t,stress*t);ds=w*(hi-lo)/2
            thrust+=st*ds;moment+=st*s*ds;shear+=dot(t,stress*n)*ds
        end
        push!(pieces,(;element=e,lo,hi))
    end
    isempty(pieces) && error("Section missed the liner")
    first(pieces).lo<0<last(pieces).hi || error("Supplied midsurface is outside the liner section")
    first(pieces).lo> -window+tol && last(pieces).hi<window-tol || error("Section window clips the liner")
    all(abs(pieces[j].hi-pieces[j+1].lo)<=16tol for j in 1:length(pieces)-1) || error("Disconnected liner section")
    (;N=thrust,M=moment,V=shear,midpoint=Tuple(mid),normal=Tuple(n),tangent=Tuple(t),
      inner_offset=first(pieces).lo,outer_offset=last(pieces).hi,
      thickness=last(pieces).hi-first(pieces).lo,pieces,trace_side,
      scope="Physical midsurface-normal section; moment positive for outer-fibre tension; quadrature split at exact quadratic element-edge intersections")
end

"CAD midsurface point and outward normal corresponding to a boundary location."
function liner_cad_station(o,point)
    if o.shape in (:ellipse,:horseshoe)
        path=opening_path(o);q=path_project(path,collect(Float64.(point)));w=path_eval(path,q.s;d=-o.tl/2)
        return w.x,w.n
    end
    if o.shape in (:superellipse4,:smooth_rectangle)
        q,n,_,_=smooth_station(o,point)
        return q-o.tl/2*n,n
    end
    c=collect(o.center);v=collect(point)-c;tl=o.tl
    if o.shape===:circle
        n=v/norm(v);return c+(o.R-tl/2)*n,n
    end
    rx=o.R;ry=o.R*o.aspect
    if o.shape===:rounded_rectangle
        r=o.fillet;corner=[sign(v[1])*(rx-r),sign(v[2])*(ry-r)]
        if abs(v[1])>rx-r && abs(v[2])>ry-r
            n=(v-corner)/norm(v-corner);return c+corner+(r-tl/2)*n,n
        end
    elseif o.shape!==:rectangle
        throw(ArgumentError("Unsupported liner CAD shape"))
    end
    # The sharp junction is not a beam section. Mid-side and regular face
    # stations exclude a complete thickness-length neighbourhood of it.
    vertical=abs(abs(v[1])-rx)<abs(abs(v[2])-ry)
    if o.shape===:rectangle
        (vertical ? abs(v[2])<ry-tl : abs(v[1])<rx-tl) || throw(ArgumentError("Sharp corner junction has no unique beam section"))
    end
    n=vertical ? [sign(v[1]),0.] : [0.,sign(v[2])]
    mid=c+v;mid[vertical ? 1 : 2]=c[vertical ? 1 : 2]+(vertical ? rx-tl/2 : ry-tl/2)*sign(v[vertical ? 1 : 2])
    mid,n
end

"Physical CAD-normal liner resultants, independent of element ordering/cuts."
function physical_liner_sections(mesh,dm,mats,x,index;ngp=5)
    o=mesh.info[:openings][index];o.tl>0 || return nothing
    keep=mesh.info[:liner_elements][index];rows=[];excluded=[]
    for (e,edge) in edge_elements(mesh,Symbol("wall_",index);mat=1),z in (-1.,0.,1.)
        xi,eta=edge==1 ? (z,-1.) : edge==2 ? (1.,z) : edge==3 ? (-z,1.) : (-1.,-z)
        N,_=shape_q9(xi,eta);pt=mesh.X[:,mesh.E[:,e]]*N
        station=try liner_cad_station(o,pt) catch err
            if o.shape===:rectangle && err isa ArgumentError
                push!(excluded,(;element=e,edge,z,point=Tuple(pt),reason=sprint(showerror,err)));continue
            end
            rethrow()
        end
        mid,n=station
        for side in (-1,1)
            s=normal_liner_section(mesh,dm,mats,x,mid,n;elements=keep,window=2o.tl,ngp,trace_side=side)
            push!(rows,(;element=e,edge,z,x=pt[1],y=pt[2],s...))
        end
    end
    (;sections=rows,excluded_corner_junctions=excluded,
      scope="Normal to physical CAD midsurface, exact element-crossing thickness integration; both one-sided traces preserved without averaging. Quadratic boundary geometry approximation remains explicit; sharp junctions excluded from beam resultants.")
end

"Circular inner hoop at frozen angles, using tagged edges rather than element ordering."
function inner_hoop_samples_geometry(mesh,dm,mats,x,index,theta)
    o=mesh.info[:openings][index]
    o.shape===:circle && o.tl>0 || throw(ArgumentError("Circular lined opening required"))
    owners=edge_elements(mesh,Symbol("liner_inner_",index);mat=2)
    length(owners)==o.Nth || error("Inner boundary edge coverage differs from declared mesh")
    all(q->q[2]==4,owners) || error("Canonical inner edge orientation required")
    cx,cy=o.center
    angle(k)=mod(atan(mesh.X[2,k]-cy,mesh.X[1,k]-cx)+pi/4,2pi)
    # Exact CAD sectors have a fixed angular origin; sort by their midpoint.
    # At a join use the increasing-angle trace, as in the accepted observer.
    sort!(owners;by=q->angle(mesh.E[8,q[1]]))
    values=ComplexF64[];geometry_error=0.
    for target in theta
        a=mod(target+pi/4,2pi);j=min(o.Nth,floor(Int,a*o.Nth/(2pi))+1)
        e=owners[j][1];X=mesh.X[:,mesh.E[:,e]]
        eta=2*(a*o.Nth/(2pi)-(j-1))-1
        for _ in 1:16
            N,dN=shape_q9(-1.,eta);v=X*N.-[cx,cy];dy=X*vec(dN[2,:])
            delta=rem2pi(atan(v[2],v[1])-target,RoundNearest)
            abs(delta)<1e-14 && break
            eta-=delta/((v[1]*dy[2]-v[2]*dy[1])/sum(abs2,v))
        end
        abs(eta)<=1+1e-10 || error("Tagged inner-angle sample left its physical edge")
        f=point_fields(X,mats[2],local_solution(dm,mesh,x,e,mats[2]),-1.,eta)
        abs(rem2pi(atan(f.y-cy,f.x-cx)-target,RoundNearest))<1e-12 || error("Frozen inner angle mismatch")
        _,hoop,_=polar(f.st,target);push!(values,hoop)
        geometry_error=max(geometry_error,abs(hypot(f.x-cx,f.y-cy)/(o.R-o.tl)-1))
    end
    (;values,geometry_error)
end
