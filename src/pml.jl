# Perfectly matched layer by complex coordinate stretching (frequency domain, e^{-i w t}).
# s(d) = 1 + (beta_r + i beta_i) (d/L)^m, d = distance into the layer. beta_i > 0 attenuates
# outgoing waves exp(i k x~) (Im x~ > 0); beta_r > 0 is a real stretch (CFS-type) that
# compresses evanescent / quasi-static near fields. With p = 0 the free surface y = 0 is never stretched in y.
# Multiaxial layer (after the M-PML of Meza-Fajardo and Papageorgiou 2008): with ratio p > 0 each layer also
# stretches the transverse direction by the fraction p of its own stretch, s_x += p (s_y - 1), s_y += p (s_x - 1),
# so the surface inside a side strip has s_y = 1 + p (s_x - 1). The element matrices keep the classical weak form
# (derivative factors 1/s and Jacobian s_x s_y): with p > 0 this is a complex-symmetric anisotropic absorbing medium,
# not a coordinate map; it differs from the split-field M-PML by the terms (d s_y/dx) F_x + (d s_x/dy) F_y and is
# not perfectly matched. Its accuracy is measured, not assumed: gate G100 (refinement of the layer, wide box).
# Motivation: with the classical layer, refining only the layer of a soft-over-stiff layered model changed the
# lining moment erratically (up to 3 %), consistent with the known instability of classical layers for media with
# backward modes (Becache, Fauqueux and Joly 2003); the multiaxial layer gave refinement-independent results.

struct PML
    x0::Float64          # stretching for |x| > x0
    y0::Float64          # stretching for y < y0 (y0 < 0)
    Lx::Float64
    Ly::Float64
    beta::ComplexF64
    m::Int
    ytop::Float64        # stretching also for y > ytop (full-space tests only; Inf for the half-space)
    ratio::Float64       # multiaxial ratio p (0 = classical PML)
end
PML(x0, y0, Lx, Ly, beta, m) = PML(x0, y0, Lx, Ly, beta, m, Inf, 0.0)
PML(x0, y0, Lx, Ly, beta, m, ytop) = PML(x0, y0, Lx, Ly, beta, m, ytop, 0.0)
function (p::PML)(x, y)
    dx = max(abs(x) - p.x0, 0.0) / p.Lx
    dy = max(p.y0 - y, y - p.ytop, 0.0) / p.Ly
    sx = 1 + p.beta * dx^p.m
    sy = 1 + p.beta * dy^p.m
    p.ratio == 0 && return (sx, sy)
    (sx + p.ratio * (sy - 1), sy + p.ratio * (sx - 1))
end

"""
    design_pml(; x0, y0, L, k, xref, attenuation=10, reach=30, m=2, R=nothing)

beta_i from the normal-incidence attenuation exp(-k beta_i L/(m+1)) = exp(-attenuation) for the
smallest propagating wavenumber k; beta_r so that the real stretched thickness is `reach` times the
distance xref from the source region to the PML (quasi-static 1/r fields are reduced to ~xref/(xref+reach*xref)).
On the extension branch, supplying an opening radius R selects zero real stretch
for Rayleigh lambda/R<100. Radius-free calls retain the historical formula.
This selection does not replace domain/PML and mesh sensitivity checks.
"""
function design_pml(; x0, y0, L, k, xref, attenuation=10.0, reach=30.0, m=2, R=nothing)
    # The explicit radius enables the wavelength-aware Rayleigh policy. Calls
    # without a radius retain the historical low-level formula and frozen data.
    R===nothing || return design_rayleigh_pml(;R,x0,y0,L,k,xref,attenuation,reach,m)
    bi = attenuation * (m + 1) / (k * L)
    br = reach * xref * (m + 1) / L
    PML(x0, y0, L, L, complex(br, bi), m)
end
