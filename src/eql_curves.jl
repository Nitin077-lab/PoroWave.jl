# Strain-dependent secant shear modulus ratio G/Gmax(gamma) and damping ratio xi(gamma) for equivalent-linear analysis.
# gamma is the (effective) engineering shear strain, as a fraction (not percent).
#
# Darendeli (2001) modified-hyperbolic model (PhD thesis, U. Texas Austin, Ch. 8, calibrated parameters phi1..phi12):
#   gamma_r [%] = (phi1 + phi2 PI OCR^phi3) (sigma'_m/p_a)^phi4,         a = phi5,
#   G/Gmax = 1 / (1 + (gamma/gamma_r)^a),
#   D_min [%] = (phi6 + phi7 PI OCR^phi8) (sigma'_m/p_a)^phi9 (1 + phi10 ln f),
#   D_Masing,a=1 [%] = (100/pi) [4 (gamma - gamma_r ln((gamma + gamma_r)/gamma_r)) / (gamma^2/(gamma + gamma_r)) - 2],
#   D_Masing = c1 D_M1 + c2 D_M1^2 + c3 D_M1^3,  c1 = -1.1143a^2 + 1.8618a + 0.2523, c2 = 0.0805a^2 - 0.0710a - 0.0095,
#              c3 = -0.0005a^2 + 0.0002a + 0.0003,
#   b = phi11 + phi12 ln N,   D [%] = b (G/Gmax)^0.1 D_Masing + D_min.
# phi = (0.0352, 0.0010, 0.3246, 0.3483, 0.9190, 0.8005, 0.0129, -0.1069, -0.2889, 0.2919, 0.6329, -0.0057),
# p_a = 101.325 kPa (1 atm); sigma'_m mean effective confining stress [Pa]; f loading frequency [Hz]; N cycles.

const DARENDELI_PHI = (0.0352, 0.0010, 0.3246, 0.3483, 0.9190, 0.8005, 0.0129, -0.1069, -0.2889, 0.2919, 0.6329, -0.0057)

struct DarendeliCurves
    PI::Float64
    OCR::Float64
    sigma_m::Float64     # Pa
    freq::Float64        # Hz
    N::Float64
    gamma_r::Float64     # reference strain (fraction)
    a::Float64
    Dmin::Float64        # fraction
    b::Float64
end

function DarendeliCurves(; PI=0.0, OCR=1.0, sigma_m, freq=1.0, N=10.0, pa=101325.0)
    all(isfinite, (PI, OCR, sigma_m, freq, N)) && PI >= 0 && OCR >= 1 && sigma_m > 0 && freq > 0 && N >= 1 ||
        throw(ArgumentError("Darendeli inputs: PI >= 0, OCR >= 1, sigma_m > 0 [Pa], freq > 0 [Hz], N >= 1"))
    p = DARENDELI_PHI; s = sigma_m / pa
    gr = (p[1] + p[2] * PI * OCR^p[3]) * s^p[4]                     # percent
    Dmin = (p[6] + p[7] * PI * OCR^p[8]) * s^p[9] * (1 + p[10] * log(freq))   # percent
    b = p[11] + p[12] * log(N)
    DarendeliCurves(PI, OCR, sigma_m, freq, N, gr / 100, p[5], Dmin / 100, b)
end

modulus_ratio(c::DarendeliCurves, gamma) = 1 / (1 + (abs(gamma) / c.gamma_r)^c.a)
function damping_ratio(c::DarendeliCurves, gamma)
    g = abs(gamma) * 100; gr = c.gamma_r * 100; a = c.a
    g == 0 && return c.Dmin
    # Masing damping of the a = 1 hyperbola; series form for gamma << gamma_r avoids cancellation
    x = g / gr
    DM1 = x < 1e-3 ? (100 / pi) * (2 / 3 * x - x^2 / 3 + x^3 / 5) :
          (100 / pi) * (4 * (g - gr * log((g + gr) / gr)) / (g^2 / (g + gr)) - 2)
    c1 = -1.1143a^2 + 1.8618a + 0.2523; c2 = 0.0805a^2 - 0.0710a - 0.0095; c3 = -0.0005a^2 + 0.0002a + 0.0003
    DM = c1 * DM1 + c2 * DM1^2 + c3 * DM1^3
    (c.b * modulus_ratio(c, gamma)^0.1 * DM) / 100 + c.Dmin
end

"""
User-defined curves: strains (fraction, ascending), G/Gmax and damping ratio (fraction) tables. Values are
interpolated linearly in log10(gamma) and held constant outside the table.
"""
struct TableCurves
    gamma::Vector{Float64}
    GG::Vector{Float64}
    xi::Vector{Float64}
    function TableCurves(gamma, GG, xi)
        length(gamma) == length(GG) == length(xi) >= 2 && issorted(gamma) && allunique(gamma) && all(>(0), gamma) &&
            all(g -> 0 < g <= 1, GG) && all(x -> 0 <= x < 1 / sqrt(2), xi) ||
            throw(ArgumentError("Table curves: ascending positive strains, 0 < G/Gmax <= 1, 0 <= xi < 1/sqrt(2)"))
        new(Float64.(gamma), Float64.(GG), Float64.(xi))
    end
end
function table_interp(t::TableCurves, v, gamma)
    g = abs(gamma)
    g <= t.gamma[1] && return v[1]
    g >= t.gamma[end] && return v[end]
    i = searchsortedlast(t.gamma, g)
    s = (log10(g) - log10(t.gamma[i])) / (log10(t.gamma[i+1]) - log10(t.gamma[i]))
    (1 - s) * v[i] + s * v[i+1]
end
modulus_ratio(t::TableCurves, gamma) = table_interp(t, t.GG, gamma)
damping_ratio(t::TableCurves, gamma) = table_interp(t, t.xi, gamma)

"""
    GmaxScaled(curves, f)

Curves of a soil whose small-strain modulus is f times the reference modulus G0 of the base material (the solvers
form the secant modulus as ratio x G0): modulus_ratio = f x G/Gmax(gamma) of `curves`, damping unchanged. With
`gmax_factor` it gives a depth-dependent (stress-dependent) small-strain stiffness profile, f = Gmax(z)/G0.
Revision R1 (Dec 2026).
"""
struct GmaxScaled{C}
    curves::C
    f::Float64
    function GmaxScaled(curves::C, f::Real) where {C}
        isfinite(f) && f > 0 || throw(ArgumentError("Gmax factor must be finite and positive"))
        new{C}(curves, Float64(f))
    end
end
modulus_ratio(s::GmaxScaled, gamma) = s.f * modulus_ratio(s.curves, gamma)
damping_ratio(s::GmaxScaled, gamma) = damping_ratio(s.curves, gamma)

"Small-strain modulus ratio of the curves (start value of the iterations): 1 except for GmaxScaled (f)."
initial_ratio(c) = 1.0
initial_ratio(s::GmaxScaled) = s.f

"""
    gmax_factor(z; zref, m=0.5, zmin=0.5, below=:power)

Gmax(z)/Gmax(zref) = (max(z, zmin)/zref)^m for a modulus proportional to the mean effective stress to the power m
(geostatic stress proportional to depth in uniform ground); z, zref, zmin depths [m]. `below = :constant` keeps the
factor 1 below zref (the reference modulus is the small-strain modulus at and below zref).
"""
function gmax_factor(z; zref, m=0.5, zmin=0.5, below::Symbol=:power)
    zref > 0 && zmin > 0 && 0 <= m <= 1 || throw(ArgumentError("gmax_factor: zref > 0, zmin > 0, 0 <= m <= 1"))
    below in (:power, :constant) || throw(ArgumentError("below must be :power or :constant"))
    below === :constant && z >= zref && return 1.0
    (max(z, zmin) / zref)^m
end

"Effective-strain ratio R_gamma = (M_w - 1)/10 (Idriss and Sun 1992); 0.65 when the magnitude is not given."
strain_ratio(Mw=nothing) = Mw === nothing ? 0.65 : (isfinite(Mw) && 1 < Mw < 10 ? (Mw - 1) / 10 : throw(ArgumentError("Invalid magnitude")))

"Geostatic mean effective stress [Pa] at depth z (water table at the surface): (1 + 2 K0)/3 (rho_sat - rho_f) g z."
function geostatic_mean_stress(m, z; K0=0.5, g=9.81)
    z > 0 || throw(ArgumentError("Depth must be positive"))
    (1 + 2K0) / 3 * (density(m) - m.rho_f) * g * z
end
