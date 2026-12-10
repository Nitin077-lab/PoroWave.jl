# Normal sections of a rectangular liner away from its corner junctions.
# The exact corner remains a two-dimensional stress observation, not a beam section.
"Resultants on native through-thickness cuts, including separately sided junction cuts."
function structured_liner_sections(mesh,dm,mats,x,index;ngp=5)
    o=mesh.info[:openings][index];o.tl>0 || return nothing
    keep=mesh.info[:liner_elements][index];length(keep)==o.Nth*o.Nl || error("Structured liner topology required")
    gp,gw=gauss1d(ngp);rows=[]
    for j in 1:o.Nth,eta in (-1.,0.,1.)
        ein=keep[j];eout=keep[(o.Nl-1)*o.Nth+j]
        Ni,_=shape_q9(-1.,eta);No,_=shape_q9(1.,eta)
        inner=mesh.X[:,mesh.E[:,ein]]*Ni;outer=mesh.X[:,mesh.E[:,eout]]*No
        cut=outer-inner;lengthcut=norm(cut);n=cut/lengthcut;t=[-n[2],n[1]];mid=(outer+inner)/2
        thrust=moment=shear=0im;lengthsum=0.
        for layer in 1:o.Nl
            e=keep[(layer-1)*o.Nth+j];Xe=mesh.X[:,mesh.E[:,e]];ue=local_solution(dm,mesh,x,e,mats[2])
            for (xi,w) in zip(gp,gw)
                N,dN=shape_q9(xi,eta);point=Xe*N;derivative=Xe*vec(dN[1,:]);ds=norm(derivative)*w
                norm(derivative/norm(derivative)-n)<1e-10 || error("Liner section is not straight through thickness")
                f=point_fields(Xe,mats[2],ue,xi,eta);stress=[f.st[1] f.st[3];f.st[3] f.st[2]]
                hoop=dot(t,stress*t);thrust+=hoop*ds;moment+=hoop*dot(point-mid,n)*ds;shear+=dot(t,stress*n)*ds;lengthsum+=ds
            end
        end
        abs(lengthsum/lengthcut-1)<1e-10 || error("Liner section integration length mismatch")
        push!(rows,(;sector=j,eta,parameter=(j-1+(eta+1)/2)/o.Nth,x=outer[1],y=outer[2],normal=Tuple(n),cut_length=lengthcut,N=thrust,M=moment,V=shear))
    end
    (;sections=rows,scope="Native straight through-thickness cuts, one-sided at sector joins. Sharp corners are diagonal joint cuts, not a unique classical beam section; retain both sides separately. Rounded-box cuts approach physical normals with Q9 geometry refinement.")
end

function rectangular_sections(mesh,dm,mats,x,index;ngp=5)
    o=mesh.info[:openings][index];o.shape===:rectangle || throw(ArgumentError("Rectangular section geometry required"))
    o.tl>0 || return nothing
    keep=mesh.info[:liner_elements][index];set=Symbol("liner_outer_",index);gp,gw=gauss1d(ngp)
    rows=[];excluded=[];ax=o.R;ay=o.R*o.aspect;cx,cy=o.center
    for (e,edge) in edge_elements(mesh,set;mat=2),z in (-1/sqrt(3),1/sqrt(3))
        xi,eta=edge==1 ? (z,-1.) : edge==2 ? (1.,z) : edge==3 ? (-z,1.) : (-1.,-z)
        nodes=mesh.E[:,e];N,_=shape_q9(xi,eta);outer=mesh.X[:,nodes]*N;n=collect(edge_normal(mesh,e,edge,z));t=[-n[2],n[1]]
        regular=abs(n[1])>.9 ? abs(outer[2]-cy)<ay-o.tl : abs(outer[1]-cx)<ax-o.tl
        if !regular
            push!(excluded,(;element=e,edge,z,x=outer[1],y=outer[2],reason="Normal cut enters the corner junction rather than the inner opening"));continue
        end
        thrust=moment=shear=0im
        for (s,w) in zip(gp,gw)
            point=outer.-(.5o.tl*(1-s)).*n
            loc=locate(mesh,point...;elements=keep);loc===nothing && error("Liner normal section leaves declared liner")
            ee,xx,yy=loc;m=mats[2]
            f=point_fields(mesh.X[:,mesh.E[:,ee]],m,local_solution(dm,mesh,x,ee,m),xx,yy)
            stress=[f.st[1] f.st[3];f.st[3] f.st[2]];hoop=sum(t.*(stress*t));weight=w*o.tl/2
            thrust+=hoop*weight;moment+=hoop*(s*o.tl/2)*weight;shear+=sum(t.*(stress*n))*weight
        end
        push!(rows,(;x=outer[1],y=outer[2],normal=Tuple(n),N=thrust,M=moment,V=shear))
    end
    (;sections=rows,excluded_corner_junctions=excluded,scope="Elastic normal-section N/M/V away from rectangular corner junctions; raw one-sided corner stresses remain in boundary traces")
end

"Inner hoop stress at exact measured angles of a native circular O-grid liner."
function inner_hoop_samples(mesh,dm,mats,x,index,theta)
    o=mesh.info[:openings][index];o.shape===:circle && o.tl>0 || throw(ArgumentError("Circular lined opening required"))
    es=mesh.info[:liner_elements][index];length(es)==o.Nth*o.Nl || error("Inner-hoop observer requires the declared structured liner")
    values=ComplexF64[];geometry_error=0.;cx,cy=o.center
    for angle in theta
        a=mod(angle+pi/4,2pi);sector=min(o.Nth,floor(Int,a*o.Nth/(2pi))+1);eta=2*(a*o.Nth/(2pi)-(sector-1))-1
        e=es[sector];Xe=mesh.X[:,mesh.E[:,e]]
        for _ in 1:12
            N,dN=shape_q9(-1.,eta);pt=Xe*N;v=pt.-[cx,cy];dy=Xe*vec(dN[2,:])
            delta=atan(sin(atan(v[2],v[1])-angle),cos(atan(v[2],v[1])-angle))
            abs(delta)<1e-14 && break
            derivative=(v[1]*dy[2]-v[2]*dy[1])/sum(abs2,v);eta-=delta/derivative
        end
        abs(eta)<=1+1e-10 || error("Inner angle observer left its sector")
        f=point_fields(Xe,mats[2],local_solution(dm,mesh,x,e,mats[2]),-1.,eta)
        observed=atan(f.y-cy,f.x-cx);abs(rem2pi(observed-angle,RoundNearest))<1e-12 || error("Frozen angular observation failed")
        _,hoop,_=polar(f.st,angle);push!(values,hoop)
        geometry_error=max(geometry_error,abs(hypot(f.x-cx,f.y-cy)-(o.R-o.tl))/(o.R-o.tl))
    end
    (;values,geometry_error)
end
