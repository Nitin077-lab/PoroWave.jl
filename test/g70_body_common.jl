include("g68_study_common.jl")
function application_cases()
    [(;family=kind,f,conductivity=kd,hydraulic=hyd) for f in (.33,3.3) for kind in ("SV","fastP") for hyd in ("impermeable","free-draining") for kd in (1e-7,1e-6,1e-5,1e-4,1e-3)]
end
application_key(c)=replace(join((c.family,string(c.f),string(c.conductivity),c.hydraulic),"_"),"."=>"p")
function application_fixture(c)
    soil=P.production_material(kD=c.conductivity);omega=2pi*c.f
    inc=P.vertical_body(soil,omega;kind=Symbol(c.family),hydraulic=:sealed,amplitude=1.)
    modes=[P.body_wavenumber(t[2]) for t in P.mode_table(soil,omega)]
    propagating=filter(k->imag(k)<.1real(k),modes)
    hyd=c.hydraulic=="impermeable" ? :sealed : :drained
    liner=P.Elastic(E=100*2soil.G*(1+soil.nu),nu=.2,rho=2500.)
    (;full=soil,omega,incfull=inc,incup=inc,liner,modes,kp=maximum(real,propagating),decaylength=1/maximum(imag,modes),
      hydraulics=Dict(:wall=>hyd,:surface=>:sealed),half=true)
end
function application_geometry(c,f,level)
    # Reuse the declared circular geometry rules, with a body-wave PML based
    # on the longest propagating mode, not only the incident SV mode.
    base=study_mesh_input((;family="Rayleigh",hydraulic=c.hydraulic),f,level)
    k=base.kwargs
    pml=P.design_body_pml(f.full,f.omega;x0=k.Lx,y0=-k.Ly,L=k.Lpml,reach=0.)
    npml=max(k.Npml,ceil(Int,sqrt(abs(pml.beta))))
    kwargs=merge(k,(;Npml=npml));d=merge(base,(;kwargs,pml))
    # Only full SYM2 is used in C: the measured symmetric envelope applies.
    forecast(ne)=ceil(Int,(1.4*.23*ne/1000+1)*1024^3)
    lower=study_grid_lower_bound(kwargs)
    forecast(lower)<=45*1024^3 || return (;status="NOT RUN",reason="Cartesian lower bound exceeds MUMPS forecast",level,elements_lower_bound=lower,forecast_bytes=forecast(lower),mesh=nothing,design=d)
    m=P.opening_mesh(;kwargs...);ne=size(m.E,2);wall=P.wall_cell_resolution(m);radial=only(m.info[:radial_resolution])
    wall.maximum_across_cell_step_bound<=d.wall_cap*(1+256eps()) && radial.maximum_across_cell_step_bound<=d.near_cap*(1+256eps()) || error("Application mesh cap failure")
    (;status=forecast(ne)<=45*1024^3 ? "READY" : "NOT RUN",reason="Measured symmetric MUMPS forecast",level,elements=ne,forecast_bytes=forecast(ne),
      wall_step=wall.maximum_across_cell_step_bound,wall_cap=d.wall_cap,near_step=radial.maximum_across_cell_step_bound,near_cap=d.near_cap,
      X_sha256=bytes2hex(sha256(reinterpret(UInt8,vec(m.X)))),E_sha256=bytes2hex(sha256(reinterpret(UInt8,vec(m.E)))),mesh=m,design=d)
end
