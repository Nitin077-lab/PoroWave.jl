# Grid-convergence uncertainty by the least-squares procedure of Eca & Hoekstra (2014, J. Comput. Phys. 262,
# 104-130), for n_g >= 4 systematically refined meshes. Implemented rules (declared in the shapes protocol):
#   fits   phi = phi0 + alpha h^p (RE), phi0 + alpha h (1), phi0 + alpha h^2 (2), phi0 + a1 h + a2 h^2 (12);
#          each unweighted and weighted (w_i = (1/h_i)/sum_j 1/h_j); the version with the smaller standard
#          deviation is kept. sigma_RE = sqrt(sum w (phi - fit)^2 n_g/(n_g - 3)) (w = 1/n_g unweighted), with
#          n_g - 2 for the one-coefficient fits.
#   error  0.5 <= p < p_th + 0.05: eps = |delta_RE(h_1)|, F_s = 1.25; otherwise (0 < p < 0.5, p >= p_th + 0.05, or
#          no monotone power fit) eps from the fixed-exponent fit (1, 2 or 12) of smallest sigma, F_s = 3.
#   uncertainty  Delta = (max phi - min phi)/(n_g - 1); sigma < Delta: U = F_s eps + sigma + |phi_1 - fit_1|,
#          else U = 3 sigma/Delta (eps + sigma + |phi_1 - fit_1|).

function lsq_fixed(hr, phi, w, basis)
    A = hcat(ones(length(hr)), [f.(hr) for f in basis]...)
    Wh = Diagonal(sqrt.(w)); c = (Wh * A) \ (Wh * phi)
    fit = A * c
    (; phi0=c[1], coef=c[2:end], fit)
end
function fit_sigma(phi, fit, w, nfree)
    ng = length(phi); nfree > 0 || return Inf
    sqrt(sum(w .* (phi .- fit) .^ 2) * ng / nfree)
end
function lsq_power(hr, phi, w)
    S(p) = (r = lsq_fixed(hr, phi, w, (h -> h^p,)); sum(w .* (phi .- r.fit) .^ 2))
    ps = exp.(range(log(0.05), log(12.0); length=600)); vals = S.(ps); k = argmin(vals)
    a = ps[max(k - 1, 1)]; b = ps[min(k + 1, length(ps))]
    g = (sqrt(5) - 1) / 2
    for _ in 1:80
        c1 = b - g * (b - a); c2 = a + g * (b - a)
        S(c1) < S(c2) ? (b = c2) : (a = c1)
    end
    p = (a + b) / 2; r = lsq_fixed(hr, phi, w, (h -> h^p,))
    (; phi0=r.phi0, alpha=r.coef[1], p, fit=r.fit)
end

"""
    grid_uncertainty(h, phi; p_th=2.0) -> NamedTuple

Numerical uncertainty U of the finest-mesh value of `phi` from n_g >= 4 meshes with representative step sizes
`h` (any common unit; only ratios matter), by the least-squares procedure of Eca & Hoekstra (2014) as stated in
the header of this file. Returns the observed order p, extrapolated phi0, error estimate eps, safety factor,
fit standard deviation sigma, data range Delta, the chosen fit, U and U relative to |phi_1|.
"""
function grid_uncertainty(h, phi; p_th=2.0)
    ng = length(h); ng == length(phi) && ng >= 4 || throw(ArgumentError("At least four meshes are required"))
    all(isfinite, h) && all(>(0), h) && all(isfinite, phi) || throw(ArgumentError("Finite positive steps and finite values required"))
    o = sortperm(h); hr = Float64.(h[o]) ./ Float64(h[o[1]]); ph = Float64.(phi[o])
    wu = fill(1 / ng, ng); ww = (1 ./ hr) ./ sum(1 ./ hr)
    Delta = (maximum(ph) - minimum(ph)) / (ng - 1)
    best(fits) = fits[argmin([f.sigma for f in fits])]
    re = best([(r = lsq_power(hr, ph, w); merge(r, (; sigma=fit_sigma(ph, r.fit, w, ng - 3), weighted=w === ww))) for w in (wu, ww)])
    fixed = NamedTuple[]
    for (name, basis, nf) in ((:h1, (h -> h,), ng - 2), (:h2, (h -> h^2,), ng - 2), (:h12, (h -> h, h -> h^2), ng - 3))
        push!(fixed, best([(r = lsq_fixed(hr, ph, w, basis); (; name, phi0=r.phi0, fit=r.fit, sigma=fit_sigma(ph, r.fit, w, nf), weighted=w === ww)) for w in (wu, ww)]))
    end
    if 0.5 <= re.p < p_th + 0.05 && isfinite(re.alpha)
        eps = abs(re.fit[1] - re.phi0); Fs = 1.25; chosen = (; name=:RE, re.phi0, re.fit, re.sigma, re.weighted)
    else
        chosen = best(fixed); eps = abs(chosen.fit[1] - chosen.phi0); Fs = 3.0
    end
    sigma = chosen.sigma; resid = abs(ph[1] - chosen.fit[1])
    U = Delta == 0 ? 0.0 : sigma < Delta ? Fs * eps + sigma + resid : 3sigma / Delta * (eps + sigma + resid)
    (; p=re.p, p_fit_sigma=re.sigma, phi0_RE=re.phi0, fit=chosen.name, weighted=chosen.weighted, phi0=chosen.phi0, eps, Fs,
       sigma, Delta, U, U_rel=U / max(abs(ph[1]), floatmin(Float64)), phi_finest=ph[1], h_rel=hr, phi=ph,
       method="Eca & Hoekstra (2014) least squares, rules as in src/post/grid_uncertainty.jl")
end
