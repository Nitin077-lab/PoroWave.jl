"""
    wall_cell_resolution(mesh; set=:wall, mat=1)

Physical resolution of cells incident on a tagged wall. The Euclidean distance
between corresponding points on the wall and its opposite element edge is a
quadratic vector polynomial. Its three Bernstein control vectors give a
conservative upper bound on that distance over the entire edge. This bounds
the across-cell step, not the cell diameter, a Jacobian condition number or a
continuum error. It is independent of a generator's nominal `dr_wall`.

Sampled normal/tangential steps and Jacobians are additional diagnostics;
sampled positive Jacobians alone are not a global map-validity proof.
"""
function wall_cell_resolution(mesh::Mesh; set=:wall, mat=1)
    haskey(mesh.sets,set) || throw(ArgumentError("Unknown wall set"))
    owners=edge_elements(mesh,set;mat)
    isempty(owners) && throw(ArgumentError("Wall has no owning material edges"))
    Set(k for (e,j) in owners for k in edge_nodes(mesh,e,j))==Set(mesh.sets[set]) ||
        throw(ArgumentError("Wall tags include nodes without owning material edges"))
    function points(X,edge,z)
        wall,opposite = edge==1 ? ((z,-1.),(z,1.)) :
                        edge==2 ? ((1.,z),(-1.,z)) :
                        edge==3 ? ((-z,1.),(-z,-1.)) :
                                  ((-1.,-z),(1.,-z))
        N,dN=shape(autoshp(X),wall...)
        No,_=shape(autoshp(X),opposite...)
        wallpoint=X*N;span=X*(No-N)
        detJ,_=jacobian(X,dN)
        (;wallpoint,span,detJ)
    end
    rows=[]
    for (e,edge) in owners
        X=mesh.X[:,mesh.E[:,e]]
        samples=[points(X,edge,z) for z in (-1.,0.,1.)]
        a,b,c=(v.span for v in samples)
        controls=(a,2b-(a+c)/2,c)
        bound=maximum(norm,controls)
        isfinite(bound) && bound>0 || throw(ArgumentError("Degenerate wall cell"))
        diagnostics=[]
        for z in (-1.,-.75,-.5,-.25,0.,.25,.5,.75,1.)
            v=points(X,edge,z);n=collect(edge_normal(mesh,e,edge,z));t=[-n[2],n[1]]
            isfinite(v.detJ) && v.detJ>0 || throw(ArgumentError("Nonpositive sampled wall Jacobian"))
            step=-dot(v.span,n)
            step>0 || throw(ArgumentError("Opposite edge is not inside the owning wall cell"))
            norm(v.span)<=bound*(1+128eps(Float64)) || error("Quadratic Bernstein bound inconsistency")
            push!(diagnostics,(;z,point=collect(v.wallpoint),normal=collect(n),
                span=collect(v.span),normal_step=step,tangential_step=dot(v.span,t),
                span_length=norm(v.span),detJ=v.detJ))
        end
        push!(rows,(;element=e,edge,across_cell_step_bound=bound,
            bernstein_controls=collect.(controls),diagnostics))
    end
    (;set,mat,edge_count=length(rows),
      maximum_across_cell_step_bound=maximum(r.across_cell_step_bound for r in rows),
      minimum_sampled_normal_step=minimum(s.normal_step for r in rows for s in r.diagnostics),
      maximum_sampled_normal_step=maximum(s.normal_step for r in rows for s in r.diagnostics),
      maximum_sampled_tangential_step=maximum(abs(s.tangential_step) for r in rows for s in r.diagnostics),
      rows,scope="Physical opposite-edge step bound for quadratic cells; no nominal-spacing or continuum-error substitution")
end
