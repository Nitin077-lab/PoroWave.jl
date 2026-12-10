# Free field of layered ground under an inclined plane wave (work package 4 of
# planning/ROBUST_SOLVER_PLAN_20261113.md).
#
# Ground: horizontal layers over a half-space, surface y = 0. Every layer is a saturated (Biot or equivalent-linear
# Biot) or a single-phase (Elastic) material; a single-phase layer above a saturated one is ground above the water
# table. A plane fast P or SV wave arrives from the half-space at an angle to the vertical. All fields share the
# factor exp(i kx x - i w t).
#
# Method (global matrix, Knopoff 1964; Schmidt and Jensen 1985). In layer j the field is a sum of down-going and
# up-going plane waves of each type (fast P, slow P, SV for a saturated layer with pore pressure; P and SV for a
# single-phase or pressure-free layer). A down-going wave is referred to the top of its layer and an up-going wave
# to the bottom, so that every exponential has modulus <= 1 and thick or strongly attenuating layers (the slow
# wave) cause no overflow. The unknown amplitudes satisfy
#   surface:    total sigma_yy = 0, sigma_xy = 0, and (W - U)_y = 0 (impermeable) or p = 0 (free-draining);
#   interface of two saturated layers: U_x, U_y, n (W - U)_y, sigma_yy, sigma_xy, p continuous;
#   interface with a single-phase (or pressure-free) layer: U_x, U_y, sigma_yy, sigma_xy continuous, and on the
#       saturated side p = 0 (water table, default) or (W - U)_y = 0 (impermeable contact);
#   half-space: the incident wave plus down-going waves only.
# The dense system is row- and column-scaled, solved by LU and refined with a 256-bit residual.

"""
    LayeredGround(thicknesses, materials; surface=:impermeable, contact=:free_draining)

Layers of the given thicknesses [m] (top to bottom) over a half-space. `materials` has one entry per layer and one
for the half-space (`Biot`, `EQBiot` or `Elastic`). `surface`: hydraulic condition of the ground surface when the top
layer is saturated. `contact`: hydraulic condition on the saturated side of a contact with a single-phase or
pressure-free layer (`:free_draining` = water table, `:impermeable`).
"""
struct LayeredGround
    tops::Vector{Float64}        # y of the top of each layer and of the half-space (tops[1] = 0, descending)
    mats::Vector{Any}
    surface::Symbol              # :sealed | :drained
    contact::Symbol              # :sealed | :drained
    function LayeredGround(thicknesses, materials; surface=:impermeable, contact=:free_draining)
        h = Float64.(collect(thicknesses))
        all(x -> isfinite(x) && x > 0, h) || throw(ArgumentError("Layer thicknesses must be finite and positive"))
        length(materials) == length(h) + 1 || throw(ArgumentError("Give one material per layer and one for the half-space"))
        all(m -> m isa Biot || m isa EQBiot || m isa Elastic, materials) ||
            throw(ArgumentError("Layer materials must be Biot, EQBiot or Elastic"))
        new(vcat(0.0, -cumsum(h)), Any[materials...], canonical_surface(surface), canonical_surface(contact))
    end
end

"Wave types of a material: fast P, slow P and SV with pore pressure, else P and SV."
layer_kinds(m) = (m isa Elastic || pressure_free(m)) ? (:fastP, :SV) : (:fastP, :slowP, :SV)
layer_alpha(m) = m isa Elastic ? 0.0 : m.alpha
layer_porosity(m) = m isa Elastic ? 0.0 : m.n

"(kappa = k^2, s = W/U - 1, sig) of a wave type of a layer material."
function layer_mode_constants(m, omega, kind)
    if m isa Elastic
        kind === :slowP && throw(ArgumentError("A single-phase layer has no slow P wave"))
        return (complex(m.rho * omega^2 / (kind === :SV ? m.G : lame(m) + 2m.G)), 0.0im, 0.0im)
    end
    if kind === :SV
        t = biot_smode(m, omega); return (ComplexF64(t[1]), ComplexF64(t[3]), 0.0im)
    end
    modes = biot_pmodes_rel(m, omega)
    kind === :slowP && length(modes) < 2 && throw(ArgumentError("A pressure-free layer has no slow P wave"))
    modes[kind === :fastP ? 1 : 2]
end

"One plane wave of a layer: exp(i (kx x + Ky (y - yref))) times the amplitudes below."
struct LayerMode
    K::NTuple{2,ComplexF64}
    U::NTuple{2,ComplexF64}
    rel::NTuple{2,ComplexF64}      # W - U
    p::ComplexF64
    kind::Symbol
    yref::Float64
end

"Unit wave of type `kind` with horizontal wavenumber kx, travelling down (`up = false`) or up, referred to yref."
function layer_mode(m, omega, kind, kx, up::Bool, yref)
    kap, s, sg = layer_mode_constants(m, omega, kind)
    k = body_wavenumber(kap)
    abs(k) > 0 || throw(ArgumentError("The fast P wave of incompressible constituents has no finite wavenumber; give a finite Biot modulus"))
    q = vertical_wavenumber(kap, kx)
    K = (ComplexF64(kx), up ? q : -q)
    U = kind === :SV ? (K[2] / k, -K[1] / k) : (K[1] / k, K[2] / k)
    LayerMode(K, U, (s * U[1], s * U[2]), kind === :SV ? 0.0im : sg / (im * k), kind, yref)
end

"State of a wave at height y (x = 0): U, W - U, p, displacement gradient, effective and total stresses."
function mode_state(m, q::LayerMode, y)
    e = exp(im * q.K[2] * (y - q.yref))
    U = (q.U[1] * e, q.U[2] * e); rel = (q.rel[1] * e, q.rel[2] * e); p = q.p * e
    gU = (im * q.K[1] * U[1], im * q.K[2] * U[1], im * q.K[1] * U[2], im * q.K[2] * U[2])     # dUx/dx, dUx/dy, dUy/dx, dUy/dy
    dv = gU[1] + gU[4]; lam = lame(m); G = m.G
    s2 = (lam * dv + 2G * gU[1], lam * dv + 2G * gU[4], G * (gU[2] + gU[3]))
    al = layer_alpha(m)
    divrel = im * (q.K[1] * rel[1] + q.K[2] * rel[2])
    (; U, rel, p, gU, s2, st=(s2[1] - al * p, s2[2] - al * p, s2[3]), divW=dv + divrel)
end

"""
Free field of a `LayeredGround`: amplitudes of every wave of every layer. `field(w, x, y)` evaluates it (same
quantities as the field of `oblique_body`); `w.residual` is the scaled residual of the interface conditions.
"""
struct LayeredWave
    ground::LayeredGround
    omega::Float64
    kx::ComplexF64
    kind::Symbol
    modes::Vector{Vector{LayerMode}}          # per layer (last: half-space, first entry = incident wave)
    amps::Vector{Vector{ComplexF64}}
    residual::Float64
end

"""
    layered_wave(ground, omega; kind=:SV, angle=0, amplitude=1, slowness=:real)

Free field of the layered ground for a plane fast P (`:fastP`) or SV wave incident from the half-space at `angle`
(rad, from the upward vertical, towards +x). `amplitude` is the solid-displacement amplitude of the incident wave at
the top of the half-space (x = 0). Horizontal wavenumber: kx = Re(k) sin(angle) (`slowness = :real`, the default: the
same real horizontal slowness in every layer) or kx = k sin(angle) (`:homogeneous`), with k the wavenumber of the
incident wave in the half-space.
"""
function layered_wave(g::LayeredGround, omega; kind=:SV, angle=0.0, amplitude=1.0, slowness=:real)
    kind in (:fastP, :SV) || throw(ArgumentError("The incident wave must be fastP or SV"))
    isfinite(omega) && omega > 0 || throw(ArgumentError("Positive finite frequency required"))
    angle isa Real && isfinite(angle) && 0 <= angle < pi / 2 || throw(ArgumentError("Angle must be real, in [0, pi/2) rad"))
    slowness in (:homogeneous, :real) || throw(ArgumentError("slowness must be :homogeneous or :real"))
    nl = length(g.mats); base = g.mats[end]; ybase = g.tops[end]
    kinc = body_wavenumber(layer_mode_constants(base, omega, kind)[1])
    kx = slowness === :real ? complex(real(kinc) * sin(angle)) : kinc * sin(angle)
    # waves: finite layer j: down-going (referred to the top), then up-going (referred to the bottom); half-space: down-going
    modes = Vector{Vector{LayerMode}}(undef, nl)
    for j in 1:nl
        m = g.mats[j]; ks = layer_kinds(m)
        down = [layer_mode(m, omega, kd, kx, false, g.tops[j]) for kd in ks]
        modes[j] = j < nl ? vcat(down, [layer_mode(m, omega, kd, kx, true, g.tops[j+1]) for kd in ks]) : down
    end
    inc = layer_mode(base, omega, kind, kx, true, ybase)
    offset = cumsum(vcat(0, length.(modes))); n = offset[end]
    A = zeros(ComplexF64, n, n); b = zeros(ComplexF64, n)
    row = 0
    hasp(m) = length(layer_kinds(m)) == 3
    # entries of a condition: quantity `sel` of every wave of layer j at height y, with sign
    function put!(r, j, y, sel, sign)
        for (c, q) in enumerate(modes[j])
            A[r, offset[j] + c] += sign * sel(mode_state(g.mats[j], q, y), g.mats[j])
        end
        j == nl && (b[r] -= sign * sel(mode_state(base, inc, y), base))          # the incident wave is known
    end
    ux(s, m) = s.U[1]; uy(s, m) = s.U[2]; syy(s, m) = s.st[2]; sxy(s, m) = s.st[3]
    pp(s, m) = s.p; flow(s, m) = layer_porosity(m) * s.rel[2]
    hyd(cond) = cond === :sealed ? flow : pp
    # ground surface
    for sel in (syy, sxy)
        row += 1; put!(row, 1, 0.0, sel, 1.0)
    end
    hasp(g.mats[1]) && (row += 1; put!(row, 1, 0.0, hyd(g.surface), 1.0))
    # interfaces
    for j in 1:nl-1
        y = g.tops[j+1]; ma = g.mats[j]; mb = g.mats[j+1]
        for sel in (ux, uy, syy, sxy)
            row += 1; put!(row, j, y, sel, 1.0); put!(row, j + 1, y, sel, -1.0)
        end
        if hasp(ma) && hasp(mb)
            for sel in (flow, pp)
                row += 1; put!(row, j, y, sel, 1.0); put!(row, j + 1, y, sel, -1.0)
            end
        elseif hasp(ma)
            row += 1; put!(row, j, y, hyd(g.contact), 1.0)
        elseif hasp(mb)
            row += 1; put!(row, j + 1, y, hyd(g.contact), 1.0)
        end
    end
    row == n || error("layered_wave: $row conditions for $n unknown amplitudes")
    rs = max.(vec(maximum(abs.(A), dims=2)), abs.(b))
    all(>(0), rs) || error("Degenerate layered system (a condition has no entries)")
    As = A ./ rs; cl = vec(maximum(abs.(As), dims=1))
    all(>(0), cl) || error("Degenerate layered system (a wave enters no condition)")
    F = lu(As ./ transpose(cl))
    c = (F \ (b ./ rs)) ./ cl
    c = setprecision(BigFloat, 256) do
        Ab = Complex{BigFloat}.(A); bb = Complex{BigFloat}.(b); cc = c
        for _ in 1:2
            d = ComplexF64.(bb - Ab * Complex{BigFloat}.(cc))
            cc = cc + (F \ (d ./ rs)) ./ cl
        end
        cc
    end
    residual = norm((A * c - b) ./ rs) / max(norm(b ./ rs), eps())
    isfinite(residual) && residual < 1e-9 || error("Layered free field: residual of the interface conditions $residual exceeds 1e-9")
    amps = [amplitude .* c[offset[j]+1:offset[j+1]] for j in 1:nl]
    push!(modes[nl], inc); push!(amps[nl], ComplexF64(amplitude))
    LayeredWave(g, Float64(omega), kx, kind, modes, amps, residual)
end

"Layer that holds the height y. On a contact of a saturated and a single-phase layer the saturated side is taken."
function layer_index(g::LayeredGround, y)
    y <= 1e-9 * max(1.0, abs(g.tops[end])) || throw(ArgumentError("Point y = $y above the ground surface"))
    nl = length(g.mats); j = nl
    for i in 1:nl-1
        if y >= g.tops[i+1]
            j = i; break
        end
    end
    tol = 1e-9 * max(1.0, abs(g.tops[end]))
    if j < nl && abs(y - g.tops[j+1]) <= tol && length(layer_kinds(g.mats[j])) < 3 && length(layer_kinds(g.mats[j+1])) == 3
        j += 1
    end
    j
end

function field(w::LayeredWave, x, y; layer=layer_index(w.ground, y))
    m = w.ground.mats[layer]
    U = zeros(ComplexF64, 2); rel = zeros(ComplexF64, 2); gU = zeros(ComplexF64, 2, 2)
    p = 0.0im; divW = 0.0im; s2 = zeros(ComplexF64, 3); st = zeros(ComplexF64, 3)
    ex = exp(im * w.kx * x)
    for (q, a) in zip(w.modes[layer], w.amps[layer])
        s = mode_state(m, q, y); c = a * ex
        U[1] += c * s.U[1]; U[2] += c * s.U[2]; rel[1] += c * s.rel[1]; rel[2] += c * s.rel[2]
        p += c * s.p; divW += c * s.divW
        gU[1, 1] += c * s.gU[1]; gU[1, 2] += c * s.gU[2]; gU[2, 1] += c * s.gU[3]; gU[2, 2] += c * s.gU[4]
        for i in 1:3
            s2[i] += c * s.s2[i]; st[i] += c * s.st[i]
        end
    end
    (; U, W=U .+ rel, gU, divW, p, s2=(s2[1], s2[2], s2[3]), st=(st[1], st[2], st[3]), relative=rel, layer)
end

"""
Time-averaged upward energy flux of a layered free field at (x, y): solid traction power plus the power of the pore
pressure on the relative flow. Constant with depth in lossless ground.
"""
function vertical_energy_flux(w::LayeredWave, x, y; layer=layer_index(w.ground, y))
    f = field(w, x, y; layer); n = layer_porosity(w.ground.mats[layer]); om = w.omega
    real(-(f.st[3] * conj(-im * om * f.U[1]) + f.st[2] * conj(-im * om * f.U[2])) + f.p * n * conj(-im * om * f.relative[2])) / 2
end
