# Plane body waves use exp(i K.x - i omega t); p is compression-positive.
# The relative vector is retained separately so large drag never requires W-U.
struct BodyMode
    K::Vector{ComplexF64}
    U::Vector{ComplexF64}
    relative::Vector{ComplexF64}
    p::ComplexF64
    kind::Symbol
end
struct BodyWave{M}
    k::ComplexF64
    omega::Float64
    modes::Vector{BodyMode}
    medium::M          # concrete material type: field() is type-stable
    hydraulic::Symbol
    residual::Float64
end
# Keep the untyped-field conversions of the former non-parametric struct (e.g. k = 1im).
BodyWave(k, omega, modes, medium::M, hydraulic, residual) where {M} = BodyWave{M}(k, omega, modes, medium, hydraulic, residual)

function body_wavenumber(z)
    k=sqrt(complex(z))
    real(k)<0 && (k=-k)
    isfinite(k) && imag(k)>=-1e-12*abs(k) || throw(ArgumentError("Non-passive body-wave branch"))
    k
end

function body_mode(m, omega, kind, direction, amplitude)
    kind in (:fastP,:slowP,:SV) || throw(ArgumentError("Mode must be fastP, slowP or SV"))
    isfinite(omega) && omega>0 || throw(ArgumentError("Positive finite frequency required"))
    length(direction)==2 && all(isfinite,direction) && norm(direction)>0 || throw(ArgumentError("Finite nonzero real direction required"))
    all(x->x isa Real,direction) || throw(ArgumentError("Propagation direction must be real"))
    isfinite(amplitude) || throw(ArgumentError("Finite amplitude required"))
    d=Float64.(collect(direction));d/=norm(d)
    if kind===:SV
        kap,s = m isa Biot ? (t=biot_smode(m,omega);(t[1],t[3])) : (m.rho*omega^2/m.G,0im)
        sg=0im;pol=[d[2],-d[1]]
    else
        if m isa Biot
            modes=biot_pmodes_rel(m,omega)
            kind===:slowP && length(modes)<2 && throw(ArgumentError("Pressure-free medium has no slow P wave"))
            kap,s,sg=modes[kind===:fastP ? 1 : 2]
        else
            kind===:slowP && throw(ArgumentError("Elastic medium has no slow P wave"))
            kap=m.rho*omega^2/(lame(m)+2m.G);s=sg=0im
        end
        pol=d
    end
    k=body_wavenumber(kap)
    abs(k)>0 || throw(ArgumentError("Zero-wavenumber incompressible P limit is not a propagating plane wave"))
    u=ComplexF64.(amplitude.*pol)
    BodyMode(k.*d,u,s.*u,kind===:SV ? 0im : sg*amplitude/(im*k),kind)
end

"Solid-displacement amplitude at the origin; SV polarization is (d_y,-d_x)."
function plane_body(m,omega;kind=:fastP,direction=(0.,1.),amplitude=1.0)
    q=body_mode(m,omega,kind,direction,amplitude)
    BodyWave(sqrt(sum(q.K.^2)),Float64(omega),[q],m,:none,0.)
end

function field(inc::BodyWave,x,y)
    m=inc.medium;U=zeros(ComplexF64,2);W=copy(U);relative=copy(U)
    gU=zeros(ComplexF64,2,2);gW=copy(gU);grelative=copy(gU);p=0.0im
    for q in inc.modes
        e=exp(im*(q.K[1]*x+q.K[2]*y));u=q.U.*e;r=q.relative.*e
        U+=u;relative+=r;W+=u+r;p+=q.p*e
        gU+=im.*u*transpose(q.K);grelative+=im.*r*transpose(q.K)
    end
    gW=gU+grelative;dv=tr(gU);G=m.G;lam=lame(m);al=alpha_of(m)
    s2=(lam*dv+2G*gU[1,1],lam*dv+2G*gU[2,2],G*(gU[1,2]+gU[2,1]))
    st=(s2[1]-al*p,s2[2]-al*p,s2[3])
    (;U,W,gU,divW=tr(gW),p,s2,st,relative,gW,grelative)
end

"Normal-incidence half-space field. Incident solid amplitude is one at y=0."
function vertical_body(m,omega;kind=:fastP,hydraulic=:sealed,amplitude=1.0)
    hydraulic in (:sealed,:drained) || throw(ArgumentError("Surface must be sealed or drained"))
    kind in (:fastP,:SV) || throw(ArgumentError("Vertical input must be fastP or SV"))
    a=body_mode(m,omega,kind,(0.,1.),amplitude)
    reflkind=kind===:SV ? [:SV] : (m isa Biot && !pressure_free(m) ? [:fastP,:slowP] : [:fastP])
    r=[body_mode(m,omega,k,(0.,-1.),1.) for k in reflkind]
    function column(q)
        f=field(BodyWave(1im,Float64(omega),[q],m,hydraulic,0.),0.,0.)
        kind===:SV && return ComplexF64[f.st[3]]
        row=ComplexF64[f.st[2]]
        length(r)==2 && push!(row,hydraulic===:sealed ? f.relative[2] : f.p)
        row
    end
    B=hcat(column.(r)...);rhs=-column(a);scale=max.(vec(maximum(abs.(B),dims=2)),abs.(rhs))
    all(>(0),scale) || error("Degenerate reflection system")
    c=(B./scale)\(rhs./scale)
    modes=vcat([a],[BodyMode(q.K,c[i].*q.U,c[i].*q.relative,c[i]*q.p,q.kind) for (i,q) in enumerate(r)])
    residual=norm((B*c-rhs)./scale)/max(norm(rhs./scale),eps())
    residual<1e-10 || error("Reflection boundary residual exceeds declared criterion")
    BodyWave(sqrt(sum(a.K.^2)),Float64(omega),modes,m,hydraulic,residual)
end

"Analytical strong-equation residuals divided by sums of physical term magnitudes."
function body_residuals(inc::BodyWave,x,y)
    m=inc.medium;w=inc.omega
    total=zeros(ComplexF64,2);fluid=copy(total);storage=0im
    ts=fs=cs=0.
    for q in inc.modes
        e=exp(im*(q.K[1]*x+q.K[2]*y));K=q.K;u=q.U.*e;r=q.relative.*e;p=q.p*e
        elastic1=-(lame(m)+m.G).*K.*sum(K.*u)
        elastic2=-m.G*sum(K.^2).*u;pressure=-im*alpha_of(m).*K.*p
        divs=elastic1+elastic2+pressure
        inertia=w^2 .*(density(m).*u+(m isa Biot && relative_inertia(m) ? mf(m).*r : zeros(2)))
        total+=divs+inertia;ts+=norm(elastic1)+norm(elastic2)+norm(pressure)+norm(inertia)
        if m isa Biot
            a=w^2*mf(m).*u;b=((relative_inertia(m) ? w^2*mff(m) : 0.)+im*w*drag(m,w)).*r;c=-im*m.n.*K.*p
            fluid+=a+b+c;fs+=norm(a)+norm(b)+norm(c)
            if !pressure_free(m)
                aa=m.invM*p;bb=im*m.alpha*sum(K.*u);cc=im*m.n*sum(K.*r)
                storage+=aa+bb+cc;cs+=abs(aa)+abs(m.alpha)*norm(K)*norm(u)+m.n*norm(K)*norm(r)
            end
        end
    end
    (;momentum=norm(total)/max(ts,floatmin(Float64)),fluid=norm(fluid)/max(fs,floatmin(Float64)),storage=abs(storage)/max(cs,floatmin(Float64)))
end

"PML sized for the longest finite propagating wavelength of the material."
function design_body_pml(m,omega; x0,y0,L,xref=x0,ytop=Inf,attenuation=10.,reach=30.,order=2,multiaxial=0.)
    tab=mode_table(m,omega);ks=[body_wavenumber(t[2]) for t in tab if abs(t[2])>0]
    kmin=minimum(real(k) for k in ks)
    all(isfinite,(x0,y0,L,xref,attenuation,reach,multiaxial)) && L>0 && kmin>0 && attenuation>0 && reach>=0 && order>=1 && 0<=multiaxial<1 || throw(ArgumentError("Invalid modal PML design"))
    p=design_pml(;x0,y0,L,k=kmin,xref,attenuation,reach,m=order)
    PML(p.x0,p.y0,p.Lx,p.Ly,p.beta,p.m,Float64(ytop),Float64(multiaxial))
end

"Frequency giving a declared incident Re(k); bracketed, without response fitting."
function omega_for_body_k(m,target;kind=:SV)
    isfinite(target) && target>0 || throw(ArgumentError("Positive finite target wavenumber required"))
    f(w)=real(plane_body(m,w;kind).k)
    hi=target*sqrt(m.G/density(m));lo=hi
    for _ in 1:80
        f(hi)>=target && break
        hi*=2
    end
    f(hi)>=target || error("Cannot bracket body-wave frequency")
    for _ in 1:80
        f(lo)<=target && break
        lo/=2
    end
    f(lo)<=target || error("Cannot bracket body-wave frequency")
    for _ in 1:100
        mid=(lo+hi)/2;v=f(mid)
        abs(v-target)<=1e-13*target && return mid
        v<target ? (lo=mid) : (hi=mid)
    end
    error("Body-wave frequency did not meet1e-13 target")
end

# ---------------------------------------------------------------------------------------------------------------
# Oblique incidence on the half-space y <= 0 (opt-in; vertical_body is unchanged).
# Branch rule for the vertical wavenumber q of a mode with K = (kx, +-q), K.K = kappa:
#   q = sqrt(kappa - kx^2) on the sheet with the cut along the NEGATIVE imaginary axis of z = kappa - kx^2,
#   i.e. arg(z) in (-pi/2, 3pi/2] and arg(q) in (-pi/4, 3pi/4].
# For a real horizontal wavenumber Im z = Im kappa >= 0, so Re q >= 0 and Im q >= 0: a reflected mode
# exp(i(kx x - q y)) both decays and carries energy into the ground (y -> -inf). Beyond a critical angle q is
# (nearly) positive imaginary (inhomogeneous, surface-bound mode). With a complex kx (homogeneous lossy incident
# wave) Im z may be slightly negative before the critical angle; the rule then keeps Re q > 0 (outgoing phase and
# energy), continuous with the lossless limit, instead of switching to the incoming root. The slow P wave has
# kappa nearly positive imaginary (diffusive) and q ~ sqrt(kappa) at every angle.
"Vertical wavenumber on the declared outgoing branch; equals body_wavenumber(kappa) for kx = 0."
function vertical_wavenumber(kap, kx)
    z = complex(kap) - complex(kx)^2
    if imag(z) > 0 || (imag(z) == 0 && real(z) >= 0)
        q = sqrt(z); real(q) < 0 && (q = -q)
    else
        q = cispi(0.25) * sqrt(-im * z)
    end
    isfinite(q) || throw(ArgumentError("Nonfinite vertical wavenumber"))
    q
end

"(kappa, s = W/U - 1, sig) of one body mode; same constants as body_mode."
function body_mode_constants(m, omega, kind)
    if kind === :SV
        m isa Biot ? (t = biot_smode(m, omega); (t[1], t[3], 0im)) : (m.rho * omega^2 / m.G, 0im, 0im)
    elseif m isa Biot
        modes = biot_pmodes_rel(m, omega)
        kind === :slowP && length(modes) < 2 && throw(ArgumentError("Pressure-free medium has no slow P wave"))
        modes[kind === :fastP ? 1 : 2]
    else
        kind === :slowP && throw(ArgumentError("Elastic medium has no slow P wave"))
        (m.rho * omega^2 / (lame(m) + 2m.G), 0im, 0im)
    end
end

"""
Body mode with a complex wave vector K (K.K = kappa, k = body_wavenumber(kappa)). Amplitude A: P mode U = A K/k,
SV mode U = A (K_y, -K_x)/k (reduces to body_mode for K = k d with real unit d); W - U = s U, p = sig A/(i k).
"""
function body_mode_K(m, omega, kind, K, amplitude)
    kap, s, sg = body_mode_constants(m, omega, kind)
    k = body_wavenumber(kap)
    abs(k) > 0 || throw(ArgumentError("Zero-wavenumber P limit is not a propagating plane wave"))
    pol = kind === :SV ? ComplexF64[K[2], -K[1]] ./ k : ComplexF64[K[1], K[2]] ./ k
    u = ComplexF64.(amplitude .* pol)
    BodyMode(ComplexF64[K[1], K[2]], u, s .* u, kind === :SV ? 0im : sg * amplitude / (im * k), kind)
end

"Internal surface key (:sealed = impermeable, :drained = free-draining, as used by run_geometry)."
function canonical_surface(h)
    h in (:impermeable, :sealed) && return :sealed
    h in (:free_draining, :drained) && return :drained
    throw(ArgumentError("Surface must be impermeable (:impermeable) or free-draining (:free_draining)"))
end

"""
    oblique_body(m, omega; kind=:fastP|:SV, angle=0 (rad, from the upward vertical, propagation towards +x),
                 hydraulic=:impermeable|:free_draining, amplitude=1, slowness=:homogeneous|:real)

Plane fast P or SV wave incident from below on the ground surface y = 0 of the half-space y <= 0, with the exactly
reflected fast P, slow P and SV waves. Incident solid amplitude `amplitude` at the origin (P: U = A K/k; SV:
U = A (K_y,-K_x)/k). Horizontal wavenumber common to all modes: kx = k sin(angle) (`slowness=:homogeneous`,
homogeneous incident wave, the default) or kx = Re(k) sin(angle) (`:real`, real horizontal slowness; the incident
wave is then inhomogeneous in a lossy medium). Surface: total sigma_yy = 0, sigma_xy = 0 and either
(W - U).n = 0 (impermeable) or p = 0 (free-draining); the 3x3 system (2x2 for a pressure-free or elastic medium)
is row- and column-scaled, refined twice with a 256-bit residual, and accepted only if its row-scaled residual is
below 1e-10. `hydraulic` also accepts the legacy names :sealed / :drained. At angle 0 the field equals vertical_body. Branch rule: vertical_wavenumber.
The relative motion W - U of every mode is carried separately (large drag never forms W - U by subtraction).
"""
function oblique_body(m, omega; kind=:fastP, angle=0.0, hydraulic=:impermeable, amplitude=1.0, slowness=:homogeneous)
    hyd = canonical_surface(hydraulic)
    kind in (:fastP, :SV) || throw(ArgumentError("Oblique input must be fastP or SV"))
    isfinite(omega) && omega > 0 || throw(ArgumentError("Positive finite frequency required"))
    angle isa Real && isfinite(angle) && 0 <= angle < pi / 2 || throw(ArgumentError("Angle must be real, in [0, pi/2) rad"))
    slowness in (:homogeneous, :real) || throw(ArgumentError("slowness must be :homogeneous or :real"))
    isfinite(amplitude) || throw(ArgumentError("Finite amplitude required"))
    kap = body_mode_constants(m, omega, kind)[1]; k = body_wavenumber(kap)
    sn, cs = sincos(Float64(angle))
    if slowness === :homogeneous
        kx = k * sn; qi = k * cs
        abs(qi - vertical_wavenumber(kap, kx)) <= 1e-10 * abs(k) || error("Incident wave is not on the declared upgoing branch")
    else
        kx = complex(real(k) * sn); qi = vertical_wavenumber(kap, kx)
    end
    a = body_mode_K(m, omega, kind, (kx, qi), amplitude)
    reflkind = m isa Biot && !pressure_free(m) ? [:fastP, :slowP, :SV] : [:fastP, :SV]
    r = [body_mode_K(m, omega, j, (kx, -vertical_wavenumber(body_mode_constants(m, omega, j)[1], kx)), 1.0) for j in reflkind]
    function column(q)
        f = field(BodyWave(1im, Float64(omega), [q], m, hyd, 0.0), 0.0, 0.0)
        row = ComplexF64[f.st[2], f.st[3]]
        length(reflkind) == 3 && push!(row, hyd === :sealed ? f.relative[2] : f.p)
        row
    end
    B = hcat(column.(r)...); rhs = -column(a)
    rs = max.(vec(maximum(abs.(B), dims=2)), abs.(rhs))
    all(>(0), rs) || error("Degenerate reflection system")
    Bs = B ./ rs; cl = vec(maximum(abs.(Bs), dims=1))
    all(>(0), cl) || error("Degenerate reflection system")
    F = lu(Bs ./ transpose(cl))
    c = (F \ (rhs ./ rs)) ./ cl
    # Two steps of iterative refinement with the residual of the (double) system formed in 256-bit arithmetic:
    # the small converted-mode coefficients (e.g. slow P) then carry the accuracy of the mode constants instead of
    # the elimination error (normal incidence: W - U agrees with vertical_body and the 256-bit referee to 1e-15).
    c = setprecision(BigFloat, 256) do
        Bb = Complex{BigFloat}.(B); rb = Complex{BigFloat}.(rhs); cc = c
        for _ in 1:2
            d = ComplexF64.(rb - Bb * Complex{BigFloat}.(cc))
            cc = cc + (F \ (d ./ rs)) ./ cl
        end
        cc
    end
    residual = norm((B * c - rhs) ./ rs) / max(norm(rhs ./ rs), eps())
    isfinite(residual) && residual < 1e-10 || error("Oblique reflection boundary residual exceeds declared criterion: $residual")
    modes = vcat([a], [BodyMode(q.K, c[i] .* q.U, c[i] .* q.relative, c[i] * q.p, q.kind) for (i, q) in enumerate(r)])
    BodyWave(k, Float64(omega), modes, m, hyd, residual)
end

"Amplitude A of a body mode (U = A K/k for P, U = A (K_y,-K_x)/k for SV, k = body_wavenumber(K.K))."
function mode_amplitude(q::BodyMode)
    k = body_wavenumber(sum(q.K .^ 2))
    q.kind === :SV ? (q.U[1] * q.K[2] - q.U[2] * q.K[1]) / k : (q.U[1] * q.K[1] + q.U[2] * q.K[2]) / k
end

"Reflection coefficients (reflected amplitude / incident amplitude) of an oblique_body or vertical_body field."
reflection_coefficients(inc::BodyWave) = Dict(q.kind => mode_amplitude(q) / mode_amplitude(inc.modes[1]) for q in inc.modes[2:end])

"""
Time-averaged vertical energy flux <J_y> = Re[-(s.e_y).conj(v) + p n conj(dw)_y]/2 with v = -i omega U and
dw = -i omega (W - U) (s total stress, tension positive; p compression positive); positive upward.
modewise=true returns the flux of each mode alone.
"""
function vertical_energy_flux(inc::BodyWave, x, y; modewise=false)
    m = inc.medium; w = inc.omega; n = m isa Biot ? m.n : 0.0
    flux(f) = real(-(f.st[3] * conj(-im * w * f.U[1]) + f.st[2] * conj(-im * w * f.U[2])) + f.p * n * conj(-im * w * f.relative[2])) / 2
    modewise || return flux(field(inc, x, y))
    [flux(field(BodyWave(inc.k, w, [q], m, inc.hydraulic, 0.0), x, y)) for q in inc.modes]
end
