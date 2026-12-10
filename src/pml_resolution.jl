"""
    pml_stretch_resolution(pml::PML, ks; fractions=nothing, axis=:x, fraction=10, nsub=16)

Opt-in diagnostic of the discrete resolution of a PML layer; it changes no design.
`ks` are the complex wavenumbers of every wave that reaches the layer (for a Biot soil the
fast P, S and, when it is not diffusive at the layer, the slow wave). `fractions` are the
element boundaries across the layer as fractions of its thickness (default: one element).

Returns
- `rho`: max over the layer of |s(d)| h(d) / (lambda_min/fraction), lambda_min = 2pi/max Re k
  (the stretched-coordinate wavelength rule; rho <= 1 satisfies it);
- `required_uniform_layers`: smallest number of equal layers with rho <= 1, i.e.
  ceil(fraction * L * |1 + beta| / lambda_min) (|s| is largest at the outer edge);
- `attenuation_longest`: one-way attenuation Im(k x~(L)) in nepers of the longest wave
  (smallest Re k) across the layer, including physical damping.
The rule is a sufficient condition in the PML line-force study (planning/PML_REPORT_20261017.txt);
it is not necessary, and with beta_i set by the longest wave it requires
O(fraction * attenuation * (m+1)/(2pi) * lambda_longest/lambda_min) layers.
"""
function pml_stretch_resolution(pml::PML, ks; fractions=nothing, axis=:x, fraction=10, nsub=16)
    axis in (:x, :y) || throw(ArgumentError("axis must be :x or :y"))
    k = ComplexF64.(collect(ks))
    !isempty(k) && all(z -> isfinite(z) && real(z) > 0 && imag(z) >= 0, k) ||
        throw(ArgumentError("Wavenumbers must be finite with positive real and nonnegative imaginary parts"))
    isfinite(fraction) && fraction > 0 && nsub >= 1 || throw(ArgumentError("fraction and nsub must be positive"))
    t = fractions === nothing ? [0.0, 1.0] : Float64.(collect(fractions))
    length(t) >= 2 && t[1] == 0 && t[end] == 1 && all(diff(t) .> 0) ||
        throw(ArgumentError("fractions must increase from 0 to 1"))
    L = axis === :x ? pml.Lx : pml.Ly
    b = pml.beta; m = pml.m
    s(u) = 1 + b * u^m
    lmin = 2pi / maximum(real, k)
    rho = 0.0
    for j in 1:length(t)-1
        h = (t[j+1] - t[j]) * L
        smax = maximum(abs(s(t[j] + (t[j+1] - t[j]) * q / nsub)) for q in 0:nsub)
        rho = max(rho, smax * h / (lmin / fraction))
    end
    klong = k[argmin(real.(k))]
    xt = L * (1 + b / (m + 1))
    (; rho, satisfied=rho <= 1, lambda_min=lmin, max_abs_stretch=abs(s(1.0)),
       required_uniform_layers=ceil(Int, fraction * L * abs(s(1.0)) / lmin * (1 - 64eps())),
       attenuation_longest=imag(klong * xt), fraction=Float64(fraction))
end
