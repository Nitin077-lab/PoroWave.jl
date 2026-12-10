# Exact C2-or-better CAD definitions for the seventh-follow-up Gmsh controls.
# All lengths SI. The smooth rectangle fixes radius AND transition length at0.2m.
const SMOOTH_GP,SMOOTH_GW = gauss1d(16)
const SMOOTH_L = pi/10 + .2
function smooth_turn(s)
    l=.2; c=SMOOTH_L-2l
    if s<=l
        z=s/l; return 5l*(z^3-z^4/2),5*(3z^2-2z^3)
    elseif s<=l+c
        return 5l/2+5*(s-l),5.
    end
    a,k=smooth_turn(SMOOTH_L-s);pi/2-a,k
end
function smooth_integral(s)
    x=y=0.
    bounds=sort!(unique([0.,min(s,.2),min(s,SMOOTH_L-.2),s]))
    for j in 1:length(bounds)-1
        lo,hi=bounds[j:j+1]
        for (z,w) in zip(SMOOTH_GP,SMOOTH_GW)
            a,_=smooth_turn((lo+hi)/2+(hi-lo)*z/2)
            x+=w*(hi-lo)/2*cos(a);y+=w*(hi-lo)/2*sin(a)
        end
    end
    x,y
end
const SMOOTH_D = first(smooth_integral(SMOOTH_L))
function smooth_cad(o,u)
    a=o.R;b=a*o.aspect;u=mod(u,1.)
    if o.shape===:superellipse4
        th=-pi/4+2pi*u;c=cos(th);s=sin(th)
        f=(c/a)^4+(s/b)^4;r=f^(-.25)
        df=4*(-c^3*s/a^4+s^3*c/b^4);dr=-r*df/(4f)
        q=[r*c,r*s];dq=[dr*c-r*s,dr*s+r*c];speed=2pi*norm(dq)
        g=[q[1]^3/a^4,q[2]^3/b^4];n=g/norm(g)
        # Implicit-curve curvature, with common factor4 cancelled.
        k=3*(q[1]^2/a^4*g[2]^2+q[2]^2/b^4*g[1]^2)/norm(g)^3
        return collect(o.center)+q,n,speed,k
    end
    o.shape===:smooth_rectangle || throw(ArgumentError("Unsupported smooth CAD"))
    side=floor(Int,4u);v=4u-side;ax,ay=isodd(side) ? (b,a) : (a,b)
    if .125<=v<=.875
        q=[ax,-ay+SMOOTH_D+(2ay-2SMOOTH_D)*(v-.125)/.75]
        n=[1.,0.];speed=4*(2ay-2SMOOTH_D)/.75;k=0.
    else
        top=v>.875;s=top ? SMOOTH_L-4*(v-.875)*SMOOTH_L : SMOOTH_L/2+4v*SMOOTH_L
        x,y=smooth_integral(s);ang,k=smooth_turn(s)
        q=[ax-SMOOTH_D+x,-ay+y];n=[sin(ang),-cos(ang)]
        top && (q[2]=-q[2];n[2]=-n[2]);speed=16SMOOTH_L
    end
    rot(v)=side==0 ? v : side==1 ? [-v[2],v[1]] : side==2 ? -v : [v[2],-v[1]]
    collect(o.center)+rot(q),rot(n),speed,k
end
"Closest exact CAD point, outward normal, parameter and curvature."
function smooth_station(o,point)
    v=Float64.(collect(point));c=collect(o.center)
    u=if o.shape===:superellipse4
        mod((atan(v[2]-c[2],v[1]-c[1])+pi/4)/(2pi),1.)
    else
        # Find a robust starting segment; all subsequent work is exact CAD.
        us=(0:63)./64
        us[argmin([sum(abs2,first(smooth_cad(o,t))-v) for t in us])]
    end
    for _ in 1:30
        q,n,speed,k=smooth_cad(o,u);t=[-n[2],n[1]];f=dot(q-v,t)
        abs(f)<2e-14 && return q,n,mod(u,1.),k
        den=speed*(1+k*dot(v-q,n));den>0 || error("Nonregular CAD projection")
        u-=clamp(f/den,-.03,.03)
    end
    q,n,_,k=smooth_cad(o,u)
    abs(dot(q-v,[-n[2],n[1]]))<1e-11 || error("CAD projection failed")
    q,n,mod(u,1.),k
end
