# Materials: Biot U-W soil (zero added mass) and single-phase elastic (liner / dry check).
# Biot (tortuosity tau, added mass): with the inertia coefficients
#       mss = (1-n)rho_s + n rho_f (tau-1),  msf = n rho_f (1-tau),  mff = n rho_f tau   (tau = 1: mss = (1-n)rho_s, msf = 0),
#   mss U'' + msf W'' = div[s'' - (aB-n) p I] - bD(U'-W'),   msf U'' + mff W'' = -n grad p + bD(U'-W'),
#   p = -M[(aB-n) div U + n div W],  s'' = lam_d tr(e) I + 2G e,  bD = n^2 rho_f g / kD,
#   total stress s = s'' - aB p I (tension +, p + in compression).
# (From Zienkiewicz's u-w form with the fluid inertia rho_f tau/n w'' and w = n(W-U).)
# invM = 1/M: invM = 0 is the ideal (incompressible-constituent) limit, invM = Inf is M = 0
# (pressure-free path: p == 0 identically, no p unknowns are created).

struct Biot
    G::Float64
    nu::Float64
    n::Float64
    rho_s::Float64
    rho_f::Float64
    alpha::Float64
    invM::Float64
    kD::Float64      # Darcy hydraulic conductivity [m/s]
    g::Float64
    tau::Float64     # tortuosity (1 = no added mass, the model of the Abaqus UEL)
    inertia::Symbol # :full or relative-fluid-acceleration-free :up
    drag_model::Symbol   # :constant (Darcy drag bD, default) or :jkd (frequency-dependent drag bD F(w), see `drag(m, w)`)
    MJ::Float64          # JKD pore-shape factor M = 8 tau k / (n Lambda^2) (1 for most granular media)
    function Biot(G, nu, n, rho_s, rho_f, alpha, invM, kD, g, tau, inertia=:full, drag_model=:constant, MJ=1.0)
        v = Float64.((G, nu, n, rho_s, rho_f, alpha, invM, kD, g, tau))
        G, nu, n, rho_s, rho_f, alpha, invM, kD, g, tau = v
        all(isfinite, (G, nu, n, rho_s, rho_f, alpha, g, tau)) ||
            throw(ArgumentError("Biot coefficients must be finite except the explicit invM/kD limits"))
        G > 0 && -1 < nu < 0.5 && 0 < n < 1 && rho_s > 0 && rho_f > 0 &&
            0 <= alpha <= 1 && g > 0 && tau >= 1 || throw(ArgumentError("Inadmissible Biot material"))
        !isnan(invM) && invM >= 0 || throw(ArgumentError("invM must be nonnegative; +Inf denotes M=0"))
        !isnan(kD) && kD > 0 || throw(ArgumentError("kD must be positive; +Inf denotes zero drag"))
        inertia in (:full,:up) || throw(ArgumentError("inertia must be full or up"))
        inertia===:up && !isfinite(kD) && throw(ArgumentError("up requires finite positive Darcy drag"))
        drag_model in (:constant,:jkd) || throw(ArgumentError("drag_model must be constant or jkd"))
        drag_model===:jkd && inertia===:up && throw(ArgumentError("jkd drag requires the full inertia model"))
        MJ = Float64(MJ); isfinite(MJ) && MJ > 0 || throw(ArgumentError("JKD shape factor MJ must be finite and positive"))
        new(v...,inertia,drag_model,MJ)
    end
end
function Biot(; G, nu, n, rho_s, rho_f, alpha, M=nothing, invM=nothing, kD, g=9.8, tau=1.0, inertia=:full,
              drag_model=:constant, MJ=1.0)
    (M === nothing) != (invM === nothing) || throw(ArgumentError("Specify exactly one of M and invM"))
    M === nothing || (!isnan(M) && M >= 0) || throw(ArgumentError("M must be nonnegative"))
    iM = invM === nothing ? (M == 0 ? Inf : 1 / M) : invM
    Biot(G, nu, n, rho_s, rho_f, alpha, iM, kD, g, tau, Symbol(inertia), Symbol(drag_model), MJ)
end
Biot(G, nu, n, rho_s, rho_f, alpha, iM, kD, g) = Biot(G, nu, n, rho_s, rho_f, alpha, iM, kD, g, 1.0)

struct Elastic
    G::Float64
    nu::Float64
    rho::Float64
    function Elastic(G, nu, rho)
        v = Float64.((G, nu, rho))
        all(isfinite, v) && v[1] > 0 && -1 < v[2] < 0.5 && v[3] > 0 ||
            throw(ArgumentError("Elastic material requires G>0, -1<nu<0.5 and rho>0, all finite"))
        new(v...)
    end
end
function Elastic(; E=nothing, G=nothing, nu, rho)
    (E === nothing) != (G === nothing) || throw(ArgumentError("Specify exactly one of E and G"))
    Elastic(G === nothing ? E / (2(1 + nu)) : G, nu, rho)
end

"""
    ViscoElastic(G, nu, rho, xi)

Single-phase solid with hysteretic damping (dry ground, verification): complex shear modulus
G* = G (1 - 2 xi^2 - 2 i xi sqrt(1 - xi^2)) for the e^{-i w t} time factor (as EQBiot), drained Poisson ratio nu kept,
so the Lame constant carries the same damping. Frequency domain only.
"""
struct ViscoElastic
    G::ComplexF64
    nu::Float64
    rho::Float64
    Gsec::Float64
    xi::Float64
    function ViscoElastic(G::Real, nu::Real, rho::Real, xi::Real)
        all(isfinite, (G, nu, rho, xi)) && G > 0 && -1 < nu < 0.5 && rho > 0 && 0 <= xi < 1 / sqrt(2) ||
            throw(ArgumentError("ViscoElastic requires G > 0, -1 < nu < 0.5, rho > 0, 0 <= xi < 1/sqrt(2)"))
        new(G * complex(1 - 2xi^2, -2xi * sqrt(1 - xi^2)), Float64(nu), Float64(rho), Float64(G), Float64(xi))
    end
end
ViscoElastic(; G, nu, rho, xi) = ViscoElastic(G, nu, rho, xi)
density(m::ViscoElastic) = m.rho
pressure_free(m::ViscoElastic) = true

lame(m) = 2m.G * m.nu / (1 - 2m.nu)
ms(m::Biot) = (1 - m.n) * m.rho_s
mf(m::Biot) = m.n * m.rho_f
# inertia coefficients with tortuosity (tau = 1 gives mss = ms, msf = 0, mff = mf exactly)
mss(m::Biot) = ms(m) + mf(m) * (m.tau - 1)
msf(m::Biot) = mf(m) * (1 - m.tau)
mff(m::Biot) = mf(m) * m.tau
drag(m::Biot) = m.n^2 * m.rho_f * m.g / m.kD
"Biot characteristic frequency omega_c = bD / (n rho_f tau) = n g / (kD tau) [rad/s]."
characteristic_omega(m::Biot) = m.n * m.g / (m.kD * m.tau)
"True when the viscous drag depends on frequency (only the frequency-domain paths accept such a material)."
dynamic_drag(m::Biot) = m.drag_model !== :constant
dynamic_drag(m) = false
"""
    drag(m, w)

Viscous drag coefficient at angular frequency `w` (time factor e^{-i w t}). `drag_model = :constant` returns the Darcy
value bD = n^2 rho_f g / kD (the same number as `drag(m)`). `drag_model = :jkd` returns bD F(w) with the dynamic
correction of Johnson, Koplik and Dashen (1987),
    F(w) = sqrt(1 - i (MJ / 2) w / omega_c),   omega_c = n g / (kD tau),
so that the dynamic permeability is k(w) = k0 / (F(w) - i w / omega_c): Darcy flow for w << omega_c and the viscous
boundary-layer drag ~ sqrt(w) for w >> omega_c. The tortuosity (inertial) part -i w / omega_c is the added mass of the
inertia coefficients and is not repeated here.
"""
drag(m::Biot, w) = m.drag_model === :constant ? drag(m) : drag(m) * sqrt(1 - im * (m.MJ / 2) * w / characteristic_omega(m))
"Refuse a frequency-dependent drag in a path that has no frequency (time integration, K-C-M operators)."
require_constant_drag(m, where) = dynamic_drag(m) && throw(ArgumentError("$where needs drag_model = :constant (frequency-dependent drag has no K, C, M form)"))
density(m::Biot) = ms(m) + mf(m)
density(m::Elastic) = m.rho
pressure_free(m::Biot) = m.invM == Inf
pressure_free(m::Elastic) = true
biotM(m::Biot) = 1 / m.invM

"Production soil of the Abaqus campaign (current_status.json 'production_material'):
Ks = 36 GPa, Kf = 2.2 GPa, k = 1e-5 m/s, G = 10 MPa, nu = 0.3, n = 0.35."
function production_material(; kD=1e-5, Ks=36e9, Kf=2.2e9, tau=1.0, inertia=:full, Sr=1.0, pg=nothing, drag_model=:constant, MJ=1.0)
    !isnan(Ks) && Ks > 0 && !isnan(Kf) && Kf > 0 ||
        throw(ArgumentError("Grain and fluid bulk moduli must be positive; +Inf denotes incompressibility"))
    # Opt-in partial saturation: Sr = 1 (default) leaves Kf untouched bit for bit.
    Kf = effective_fluid_modulus(Kf; Sr=Sr, pg=pg)
    G, nu, n = 1e7, 0.3, 0.35
    Kd = 2G * (1 + nu) / (3(1 - 2nu))
    a = 1 - Kd / Ks
    M = 1 / (n / Kf + (a - n) / Ks)
    Biot(G=G, nu=nu, n=n, rho_s=2650.0, rho_f=1000.0, alpha=a, M=M, kD=kD, tau=tau, inertia=inertia, drag_model=drag_model, MJ=MJ)
end

"Hydraulic diffusivity c_h = (kD/gamma_w) M(lam+2G)/(lam+2G+aB^2 M) (research plan Eq. chi)."
function diffusivity(m::Biot)
    pressure_free(m) && return 0.0
    P = lame(m) + 2m.G
    kw = m.kD / (m.rho_f * m.g)
    m.invM == 0 ? kw * P / m.alpha^2 : kw * biotM(m) * P / (P + m.alpha^2 * biotM(m))
end

"Regime numbers of the research plan: omega/omega_c, chi_R, chi_lambda, delta/R."
function regime(m::Biot, omega, R, lambda)
    T = 2pi / omega
    ch = diffusivity(m)
    wc = m.n * m.g / (m.kD * m.tau)          # Biot's characteristic frequency bD/(n rho_f tau)
    (omega_over_omegac=omega / wc, omega_c=wc, c_h=ch, chi_R=T * ch / R^2, chi_lambda=T * ch / lambda^2,
     delta=sqrt(ch * T), delta_over_R=sqrt(ch * T) / R)
end

"Same constitutive material, explicitly selected relative-inertia approximation."
with_inertia(m::Biot,model)=Biot(m.G,m.nu,m.n,m.rho_s,m.rho_f,m.alpha,m.invM,m.kD,m.g,m.tau,Symbol(model),m.drag_model,m.MJ)
with_inertia(m::Elastic,model)=model===:full ? m : throw(ArgumentError("up requires a Biot soil"))
relative_inertia(m::Biot)=m.inertia===:full
relative_inertia(::Elastic)=true
relative_inertia(::ViscoElastic)=true
# Absorbing-layer setups pass `nothing` as a material placeholder; it carries no u-p restriction.
relative_inertia(::Nothing)=true
"U-W mass blocks (UU,UW,WU,WW); up retains skeleton acceleration in fluid momentum."
inertia_blocks(m::Biot)=relative_inertia(m) ? (mss(m),msf(m),msf(m),mff(m)) : (ms(m),0.,mf(m),0.)

# ---------------------------------------------------------------------------------------------------------------
# Partial saturation (material option only). Occluded gas bubbles at the pore pressure p_g are added to the pore
# water through the Wood (Reuss) average of the fluid compressibility,
#     1/Kf_eff = Sr/Kw + (1 - Sr)/p_g ,     p_g = p_atm + rho_w g z_ref  (isothermal ideal gas, K_gas = p_g),
# with z_ref the depth below the water table at which the gas pressure is evaluated (in the examples: the depth of
# the tunnel centre). The Biot modulus follows from 1/M = n/Kf_eff + (alpha - n)/Ks. Sr = 1 returns Kw exactly.
const P_ATM = 101325.0

"Absolute gas pressure p_g = p_atm + rho_w g z_ref [Pa] at depth z_ref [m] below the water table."
function gas_pressure(z_ref; p_atm=P_ATM, rho_w=1000.0, g=9.81)
    all(isfinite, (z_ref, p_atm, rho_w, g)) && z_ref >= 0 && p_atm > 0 && rho_w > 0 && g > 0 ||
        throw(ArgumentError("gas_pressure needs finite z_ref >= 0 and positive p_atm, rho_w, g"))
    p_atm + rho_w * g * z_ref
end

"Effective pore-fluid bulk modulus of water with occluded gas: 1/Kf = Sr/Kw + (1-Sr)/pg; Sr = 1 returns Kw exactly."
function effective_fluid_modulus(Kw; Sr=1.0, pg=nothing)
    isfinite(Sr) && 0 < Sr <= 1 || throw(ArgumentError("Degree of saturation Sr must lie in (0, 1]"))
    Sr == 1 && return Kw
    pg === nothing && throw(ArgumentError("Partial saturation (Sr < 1) needs the gas pressure pg (see gas_pressure)"))
    isfinite(pg) && pg > 0 || throw(ArgumentError("Gas pressure pg must be finite and positive"))
    !isnan(Kw) && Kw > 0 || throw(ArgumentError("Water bulk modulus must be positive"))
    1 / (Sr / Kw + (1 - Sr) / pg)
end

"Drained skeleton bulk modulus (3-D) K_d = lambda + 2G/3."
drained_bulk(m) = lame(m) + 2m.G / 3
"Undrained (Gassmann) bulk modulus K_u = K_d + alpha^2 M (K_u = Inf for invM = 0, K_d for M = 0)."
undrained_bulk(m::Biot) = m.invM == 0 ? Inf : pressure_free(m) ? drained_bulk(m) : drained_bulk(m) + m.alpha^2 * biotM(m)
"Skempton pore-pressure coefficient B = alpha M / (K_d + alpha^2 M) (B = 1/alpha for invM = 0, 0 for M = 0)."
skempton_B(m::Biot) = m.invM == 0 ? 1 / m.alpha : pressure_free(m) ? 0.0 : m.alpha * biotM(m) / undrained_bulk(m)
