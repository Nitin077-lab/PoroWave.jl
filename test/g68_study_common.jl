include("common.jl");using SHA
include("c1_curve_metrics.jl")
stream_result(io,p::P.PML)=stream_result(io,(;p.x0,p.y0,p.Lx,p.Ly,p.beta,p.m,p.ytop))
const STUDY_R=2.
function study_cases()
    vcat([(;family="Rayleigh",f,conductivity=kd,hydraulic=hyd) for f in (.33,3.3,33.) for kd in (1e-5,1e-4,1e-3,1e-2,.1,1.) for hyd in ("impermeable","free-draining")],
         [(;family="SV_fullspace",f=nothing,conductivity=kd,hydraulic="impermeable") for kd in (1e-5,1e-4,1e-3,1e-2,.1,1.)])
end
study_key(c)=replace(join((c.family,c.f===nothing ? "kR05" : string(c.f),string(c.conductivity),c.hydraulic),"_"),"."=>"p")
function study_fixture(c)
    full=P.production_material(kD=c.conductivity);up=P.with_inertia(full,:up)
    omega=c.family=="Rayleigh" ? 2pi*c.f : P.omega_for_body_k(full,.5/STUDY_R;kind=:SV)
    incident(m)=c.family=="Rayleigh" ? P.rayleigh(m,omega;hydraulic=:sealed,ux0=1.) : P.plane_body(m,omega;kind=:SV,direction=(1.,0.),amplitude=1.)
    incfull=incident(full);incup=incident(up)
    modes=vcat([P.body_wavenumber(t[2]) for t in P.mode_table(full,omega)], [P.body_wavenumber(t[2]) for t in P.mode_table(up,omega)])
    propagating=filter(k->imag(k)<.1real(k),modes)
    isempty(propagating) && error("No propagating mesh scale")
    kp=maximum(real,propagating);decaylength=1/maximum(imag,modes)
    liner=P.Elastic(E=100*2full.G*(1+full.nu),nu=.2,rho=2500.)
    hyd=c.hydraulic=="impermeable" ? :sealed : :drained
    half=c.family=="Rayleigh";hydraulics=half ? Dict(:wall=>hyd,:surface=>:sealed) : Dict(:wall=>hyd)
    (;full,up,omega,incfull,incup,modes,kp,decaylength,liner,hydraulics,half)
end
function study_mesh_input(c,f,level)
    R=STUDY_R;half=f.half
    # Accepted circular families: Part C N128/192 with 4/6 liner layers;
    # G58 full-space N144/288 with at least six liner layers. The updated
    # physical wall and radial caps apply to both, never just nominal spacing.
    nth=half ? (level==0 ? 128 : 192) : (level==0 ? 144 : 288)
    scale=level==0 ? 1. : 1.5
    nr=half ? (level==0 ? 4 : 6) : (level==0 ? 6 : 12)
    dr=min(R/200,f.decaylength/8)/(level==0 ? 1. : 2.)
    hmax=min(.4R,2pi/(12f.kp))/scale
    # Full-space accepted G58 near field resolves the attenuating slow mode;
    # half-space C1 rule resolves its wall layer, with phase cap in the domain.
    half || (hmax=min(hmax,.7f.decaylength/scale))
    Lx=half ? 8R : 2.1R;Ly=half ? 10R : 2.1R;Lpml=half ? 8R : 1.5R
    if half
        # Identical PML in a model pair. Design for the longest of both
        # Rayleigh wavelengths and enforce the short-wave reach-zero policy.
        k=min(real(f.incfull.k),real(f.incup.k))
        pml=P.design_pml(;R,x0=Lx,y0=-Ly,L=Lpml,k,xref=Lx)
    else
        k=minimum(real,(prop for prop in f.modes if imag(prop)<.1real(prop)))
        base=P.design_pml(;x0=Lx,y0=-Ly,L=Lpml,k,xref=Lx,reach=0.)
        pml=P.PML(Lx,-Ly,Lpml,Lpml,base.beta,base.m,Ly)
    end
    npml=max(ceil(Int,32scale),ceil(Int,sqrt(abs(pml.beta))),ceil(Int,Lpml/hmax))
    opening=(;R,center=half ? (0.,-2R) : (0.,0.),tl=.05R,Nth=nth,Nl=nr,Ls=1.3R,dr_wall=dr,growth=1.2,slip=false,radial_refinement=:auto)
    kwargs=(;openings=[opening],halfspace=half,a=half ? 4R : 1.6R,d=half ? 6R : 1.6R,top=half ? 6R : 1.6R,Lx,Ly,Lpml,Npml=npml,hmax,hydraulics=f.hydraulics)
    (;kwargs,pml,wall_cap=dr/(c.hydraulic=="free-draining" ? 2 : 1),near_cap=hmax/(c.hydraulic=="free-draining" ? 2 : 1))
end
function study_grid_lower_bound(kwargs)
    o=only(kwargs.openings);cx,cy=o.center
    xp=[(cx-o.Ls,cx+o.Ls,o.Nth÷4)];yp=[(cy-o.Ls,cy+o.Ls,o.Nth÷4)]
    xsp=vcat([-kwargs.Lx,-kwargs.a,kwargs.a,kwargs.Lx],collect(range(-kwargs.Lx-kwargs.Lpml,-kwargs.Lx;length=kwargs.Npml+1)),collect(range(kwargs.Lx,kwargs.Lx+kwargs.Lpml;length=kwargs.Npml+1)))
    ysp=vcat([-kwargs.Ly,-kwargs.d],kwargs.halfspace ? [0.] : [kwargs.top,kwargs.Ly],collect(range(-kwargs.Ly-kwargs.Lpml,-kwargs.Ly;length=kwargs.Npml+1)),kwargs.halfspace ? Float64[] : collect(range(kwargs.Ly,kwargs.Ly+kwargs.Lpml;length=kwargs.Npml+1)))
    xl=P.opening_axis(-kwargs.Lx-kwargs.Lpml,kwargs.Lx+kwargs.Lpml,xsp,xp,kwargs.hmax)
    yl=P.opening_axis(-kwargs.Ly-kwargs.Lpml,kwargs.halfspace ? 0. : kwargs.Ly+kwargs.Lpml,ysp,yp,kwargs.hmax)
    # Exactly counts Cartesian cells, excludes the replaced patch, and adds
    # liner cells. Soil patch cells are positive, so this is a strict lower bound.
    (length(xl)-1)*(length(yl)-1)-(o.Nth÷4)^2+o.Nth*o.Nl
end
function study_memory(ne)
    # Conservative initial SYM0 allowance, not a measured nonsymmetric rate:
    # twice the symmetric envelope 1.4*0.23 GiB/1000 elements, plus 1 GiB.
    ceil(Int,(2*1.4*.23*ne/1000+1)*1024^3)
end
function study_geometry(c,f,level)
    d=study_mesh_input(c,f,level);lower=study_grid_lower_bound(d.kwargs)
    study_memory(lower)<=45*1024^3 || return (;status="NOT RUN",reason="Cartesian lower-bound count exceeds conservative general-MUMPS forecast",level,elements_lower_bound=lower,forecast_bytes=study_memory(lower),mesh=nothing,design=d)
    m=P.opening_mesh(;d.kwargs...);ne=size(m.E,2);forecast=study_memory(ne)
    wall=P.wall_cell_resolution(m);radial=only(m.info[:radial_resolution])
    cap=wall.maximum_across_cell_step_bound<=d.wall_cap*(1+256eps()) && radial.maximum_across_cell_step_bound<=d.near_cap*(1+256eps())
    cap || error("Generated circular geometry violates predeclared physical caps")
    (;status=forecast<=45*1024^3 ? "READY" : "NOT RUN",reason=forecast<=45*1024^3 ? "Geometry caps pass; assembly awaits fresh available memory" : "General-MUMPS forecast exceeds 45GiB",level,elements=ne,forecast_bytes=forecast,
      wall_step=wall.maximum_across_cell_step_bound,wall_cap=d.wall_cap,near_step=radial.maximum_across_cell_step_bound,near_cap=d.near_cap,
      X_sha256=bytes2hex(sha256(reinterpret(UInt8,vec(m.X)))),E_sha256=bytes2hex(sha256(reinterpret(UInt8,vec(m.E)))),mesh=m,design=d)
end
without_mesh(g)=NamedTuple{Tuple(k for k in keys(g) if k!=:mesh)}(Tuple(v for (k,v) in pairs(g) if k!=:mesh))

function study_comparison(a,b;matched=false)
    out=Dict{String,Any}()
    for q in keys(b.curves)
        fine=b.curves[q]
        if matched
            a.angles[q]==b.angles[q] || error("Matched model curves need identical observation points")
            old=a.curves[q]
        else
            # Native circular nodes are exact uniform angles; the established
            # liner observer stores angles rounded to 1e-6 rad. Reconstruct
            # the exact fine grid before evaluating the entire coarse band.
            n=length(fine);ids=mod.(round.(Int,b.angles[q].*(n/(2pi))),n)
            length(unique(ids))==n || error("Fine angular aliases")
            target=ids.*(2pi/n)
            maximum(abs.(mod.(b.angles[q]-target.+pi,2pi).-pi))<=5.1e-7 || error("Fine angular metadata exceeds historical rounding bound")
            old=c1_native_band(a.curves[q],a.angles[q],target)
        end
        delta=old-fine;pk=maximum(abs,fine);l2=norm(fine)
        if pk==0 || l2==0
            out[q]=(;peak=nothing,L2=nothing,absolute_peak=maximum(abs,delta),pass=all(iszero,delta))
        else
            peak=maximum(abs,delta)/pk;L2=norm(delta)/l2
            out[q]=(;peak,L2,absolute_peak=maximum(abs,delta),reference_peak=pk,
                signed_peak_demand=(maximum(abs,old)-pk)/pk,pass=max(peak,L2)<.005)
        end
    end
    (;pass=all(r.pass for r in values(out)),metrics=out,
      scope=matched ? "Direct difference on identical native points; no angular reconstruction" : "Full native coarse Fourier band at exact fine circular nodes; no phase fit/filter; metadata rounding removed geometrically")
end
