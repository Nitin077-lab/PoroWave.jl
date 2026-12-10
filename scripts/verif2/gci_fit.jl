# Least-squares numerical uncertainty after Eca & Hoekstra (2014, J. Comput. Phys. 262, 104-130).
using LinearAlgebra
# ---------------- least-squares uncertainty (Eca & Hoekstra 2014) ----------------
"Least squares for phi = phi0 + alpha*h^p (p free, by 1-D search), optionally weighted w_i ~ 1/h_i."
function fit_free(h, f; weighted=false)
    w = weighted ? (1 ./ h) ./ sum(1 ./ h) : fill(1 / length(h), length(h))
    best = (; S=Inf, p=NaN, f0=NaN, a=NaN)
    for p in exp.(range(log(0.05), log(8.0); length=4000))
        X = hcat(ones(length(h)), h .^ p); W = Diagonal(w)
        c = (X' * W * X) \ (X' * W * f)
        S = sum(w .* (f .- X * c) .^ 2)
        S < best.S && (best = (; S, p, f0=c[1], a=c[2]))
    end
    fitv = best.f0 .+ best.a .* h .^ best.p
    sig = sqrt(sum((weighted ? length(h) .* w : ones(length(h))) .* (f .- fitv) .^ 2) / (length(h) - 3))
    (; best..., sigma=sig, fit=fitv, kind=weighted ? "weighted p free" : "p free")
end
function fit_fixed(h, f, pows; weighted=false)
    w = weighted ? (1 ./ h) ./ sum(1 ./ h) : fill(1 / length(h), length(h))
    X = hcat(ones(length(h)), [h .^ q for q in pows]...); W = Diagonal(w)
    c = (X' * W * X) \ (X' * W * f); fitv = X * c
    sig = sqrt(sum((weighted ? length(h) .* w : ones(length(h))) .* (f .- fitv) .^ 2) / (length(h) - 1 - length(pows)))
    (; f0=c[1], coef=c[2:end], sigma=sig, fit=fitv, kind=(weighted ? "weighted " : "") * "p = " * join(pows, "&"))
end
"Uncertainty of the finest-grid value; h(1) is the finest grid. Returns all fits and the selected estimate."
function ls_uncertainty(h, f)
    ng = length(h); dphi = (maximum(f) - minimum(f)) / (ng - 1)
    free = [fit_free(h, f), fit_free(h, f; weighted=true)]
    sel = free[argmin([q.sigma for q in free])]; p = sel.p
    alts = [fit_fixed(h, f, [1]), fit_fixed(h, f, [1]; weighted=true), fit_fixed(h, f, [2]), fit_fixed(h, f, [2]; weighted=true),
            fit_fixed(h, f, [1, 2]), fit_fixed(h, f, [1, 2]; weighted=true)]
    if 0.5 <= p < 2.1
        eps = abs(f[1] - sel.f0); Fs = 1.25; used = sel.kind; sig = sel.sigma; fit1 = sel.fit[1]
    else
        a = alts[argmin([q.sigma for q in alts])]
        if p >= 2.1  # E&H: smaller of the free-p and p = 2 error estimates
            e2 = alts[argmin([q.sigma for q in alts[3:4]]) + 2]
            eps = min(abs(f[1] - sel.f0), abs(f[1] - e2.f0)); a = abs(f[1] - sel.f0) <= abs(f[1] - e2.f0) ? sel : e2
        else
            eps = abs(f[1] - a.f0)
        end
        Fs = 3.0; used = a.kind; sig = a.sigma; fit1 = a.fit[1]
    end
    U = sig < dphi ? Fs * eps + sig + abs(f[1] - fit1) : 3 * sig / dphi * (eps + sig + abs(f[1] - fit1))
    dM = maximum(f) - minimum(f)
    (; p_observed=p, fit_used=used, Fs, eps, sigma=sig, delta_phi=dphi, U, U_rel=U / abs(f[1]),
       data_range=dM, U_dataRange_rel=3dM / abs(f[1]), extrapolated=sel.f0,
       fits=[(; kind=q.kind, f0=q.f0, sigma=q.sigma, p=hasproperty(q, :p) ? q.p : nothing) for q in vcat(free, alts)])
end
"Classical three-grid order and GCI for consecutive triplets (ratio sqrt 2)."
function triplet(f1, f2, f3, r)
    e21 = f2 - f1; e32 = f3 - f2
    p = (e21 == 0 || e32 == 0 || sign(e21) != sign(e32)) ? NaN : log(abs(e21 / e32)) / log(r)
    (; order=isfinite(p) ? p : nothing, monotone=isfinite(p), change_fine=abs(e32 / f3))
end

