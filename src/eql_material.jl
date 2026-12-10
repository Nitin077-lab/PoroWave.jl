# Equivalent-linear (strain-compatible) Biot soil and a mass-damped Biot copy for time-domain absorbing layers.
#
# EQBiot: the Biot material of material.jl with a complex secant skeleton shear modulus
#     G* = G_sec (1 - 2 xi^2 - 2 i xi sqrt(1 - xi^2))
# This is the SHAKE91 complex modulus G(1 - 2 xi^2 + 2 i xi sqrt(1 - xi^2)) written for the e^{-i w t} time factor of
# PoroWave (complex conjugate; |G*| = G_sec, loss angle 2 xi to first order). The drained Poisson ratio nu is kept, so
# lambda* = 2 G* nu / (1 - 2 nu) is complex as well (the same hysteretic damping acts on the drained bulk modulus).
# Porosity, densities, Biot coefficient alpha, Biot modulus M (invM), conductivity kD, tortuosity and the inertia
# model are those of the small-strain base material and are not changed; the fluid drag is unchanged.
# The frequency-independent complex modulus is the frequency-domain (SHAKE-type) model; it has no causal
# time-domain counterpart and is used only by the frequency-domain path.

struct EQBiot
    G::ComplexF64     # complex secant shear modulus G*
    nu::Float64
    n::Float64
    rho_s::Float64
    rho_f::Float64
    alpha::Float64
    invM::Float64
    kD::Float64
    g::Float64
    tau::Float64
    inertia::Symbol
    Gsec::Float64     # secant modulus G_sec = |G*|
    xi::Float64       # hysteretic damping ratio
    base::Biot        # small-strain material (G = G_max)
end

"Strain-compatible copy of the Biot material `b` with secant modulus `Gsec` and damping ratio `xi`."
function EQBiot(b::Biot, Gsec::Real, xi::Real)
    isfinite(Gsec) && Gsec > 0 || throw(ArgumentError("Secant modulus must be finite and positive"))
    isfinite(xi) && 0 <= xi < 1 / sqrt(2) || throw(ArgumentError("Damping ratio must lie in [0, 1/sqrt(2))"))
    Gc = Gsec * complex(1 - 2xi^2, -2xi * sqrt(1 - xi^2))
    EQBiot(Gc, b.nu, b.n, b.rho_s, b.rho_f, b.alpha, b.invM, b.kD, b.g, b.tau, b.inertia, Float64(Gsec), Float64(xi), b)
end

for f in (:ms, :mf, :mss, :msf, :mff, :drag, :density, :pressure_free, :biotM, :relative_inertia, :inertia_blocks)
    @eval $f(m::EQBiot) = $f(m.base)
end
drag(m::EQBiot, w) = drag(m.base, w)
dynamic_drag(m::EQBiot) = dynamic_drag(m.base)

"""
EQL_CONSTANT_BULK[] (default false): bulk modulus of the strain-compatible skeleton.
false: the drained Poisson ratio is kept, lambda* = 2 G* nu / (1 - 2 nu), so the drained bulk modulus softens with G and
       carries the same hysteretic damping (the model of the paper, unchanged).
true:  the drained bulk modulus is kept at its small-strain real value K_d, lambda* = K_d - 2 G*/3, so only the shear
       modulus softens and only the shear response is damped (sensitivity study of the review, Nov 2026).
"""
const EQL_CONSTANT_BULK = Ref(false)
lame(m::EQBiot) = EQL_CONSTANT_BULK[] ? (lame(m.base) + 2m.base.G / 3) - 2m.G / 3 : 2m.G * m.nu / (1 - 2m.nu)

"""
DampedBiot: Biot material with an additional mass-proportional viscous damping C += a0 M (both phases), used as a
graded absorbing layer by the time-domain (HHT) path and the matching frequency-domain operator K - i w C - w^2 M.
"""
struct DampedBiot
    b::Biot
    a0::Float64
    function DampedBiot(b::Biot, a0::Real)
        isfinite(a0) && a0 >= 0 || throw(ArgumentError("a0 must be finite and nonnegative"))
        new(b, Float64(a0))
    end
end
for f in (:ms, :mf, :drag, :density, :pressure_free, :relative_inertia, :inertia_blocks)
    @eval $f(m::DampedBiot) = $f(m.b)
end
drag(m::DampedBiot, w) = drag(m.b, w)
dynamic_drag(m::DampedBiot) = dynamic_drag(m.b)
