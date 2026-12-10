# One-dimensional layered Biot column for vertically incident SV waves (free field of the equivalent-linear model).
#
# The column uses the SAME mixed Q9/Q1 U-W-p element as the 2-D model: every column element is the Q9/Q1 rectangle
# of a 2-D mesh row, and the x-independent field is imposed by summing the element rows/columns of the three nodes of
# each level (bottom 1-5-2, middle 8-9-6, top 4-7-3; pressure 1-2 / 4-3). Per unit width, this reduction is the exact
# restriction of the 2-D discretization to x-independent fields, so a 2-D mesh whose rows are the column elements
# reproduces the column solution exactly (DRM incident field of the layered model).
# For vertical SV, (Ux, Wx) decouple exactly from (Uy, Wy, p) (asserted); p = Uy = Wy = 0. Vertical P (and oblique or
# Rayleigh input) is not covered by the column.
# Base: elastic (Biot) half-space below y = y_base, with the upgoing incident SV wave u_I = A e^{i k (y - y_base)}
# (k: Biot S-wave wavenumber of the base, Im k >= 0) and an outgoing downgoing wave. With s''_xy = G dUx/dy and no
# fluid traction (p = 0), the boundary term of the weak form at the base node is
#     t_x = -s''_xy(y_base) = -2 i k G A + i k G Ux(y_base),
# i.e. the dashpot -i k G on the base Ux (= -i w rho V_S for an elastic base) and the load -2 i k G A (= 2 rho V_S v_I).
# Control motions: :outcrop (2A, motion of an outcrop of the base half-space), :within (total base motion),
# :surface (column top motion). All column results are per unit control displacement amplitude.

"Layered column: layer boundaries `y` (0 = top, strictly descending to the base y[end] < 0), `ns` Q9 elements per
layer (odd), per-layer materials (Biot / EQBiot), base half-space material."
struct BiotColumn
    y::Vector{Float64}
    ns::Int
    mats::Vector{Any}
    base::Biot
    ps::Float64
    function BiotColumn(y, ns, mats, base; ps=base.G)
        y = Float64.(collect(y))
        length(y) >= 2 && y[1] == 0 && all(<(0), diff(y)) || throw(ArgumentError("Column boundaries must start at 0 and descend"))
        isodd(ns) && ns >= 1 || throw(ArgumentError("ns must be odd (layer mid-depth at an element centre)"))
        length(mats) == length(y) - 1 || throw(ArgumentError("One material per layer required"))
        all(m -> m isa Biot || m isa EQBiot, mats) || throw(ArgumentError("Column layers must be Biot or EQBiot"))
        n0 = mats[1].n
        all(m -> m.n == n0 && m.rho_s == mats[1].rho_s && m.rho_f == mats[1].rho_f, mats) && base.n == n0 ||
            throw(ArgumentError("Uniform porosity and densities required (no porosity jumps)"))
        new(y, ns, Any[mats...], base, Float64(ps))
    end
end

"Element boundaries of the column (top to base) and the layer of each element."
function column_elements(c::BiotColumn)
    yb = Float64[0.0]; lay = Int[]
    for i in 1:length(c.y)-1
        for s in 1:c.ns
            push!(yb, s == c.ns ? c.y[i+1] : c.y[i] + (c.y[i+1] - c.y[i]) * s / c.ns); push!(lay, i)
        end
    end
    yb, lay
end

"Column levels: element corners and midsides, top (1) to base."
function column_levels(c::BiotColumn)
    yb, _ = column_elements(c)
    lv = Float64[yb[1]]
    for e in 1:length(yb)-1
        push!(lv, (yb[e] + yb[e+1]) / 2, yb[e+1])
    end
    lv
end

const COL_LEVEL = (1, 1, 3, 3, 1, 2, 3, 2, 2)    # Q9 node -> level (1 bottom, 2 middle, 3 top)

"Reduced SV (Ux, Wx) element matrix [Ux_b, Wx_b, Ux_m, Wx_m, Ux_t, Wx_t] per unit width; asserts SV/P decoupling."
function column_element_sv(m, ybot, ytop, omega; ps=1.0)
    h = ytop - ybot; w = h
    X = [0.0 w w 0.0 w/2 w w/2 0.0 w/2; ybot ybot ytop ytop ybot (ybot+ytop)/2 ytop (ybot+ytop)/2 (ybot+ytop)/2]
    S = element_matrix(X, m, omega; ps=ps)
    nt = size(S, 1)
    R = zeros(nt, 14)      # column local dofs: 4(L-1)+c (c: Ux, Uy, Wx, Wy), p_b = 13, p_t = 14
    for k in 1:9
        L = COL_LEVEL[k]
        R[2k-1, 4(L-1)+1] = 1; R[2k, 4(L-1)+2] = 1
        R[18+2k-1, 4(L-1)+3] = 1; R[18+2k, 4(L-1)+4] = 1
    end
    if nt == 40
        R[37, 13] = 1; R[38, 13] = 1; R[39, 14] = 1; R[40, 14] = 1
    end
    Sc = transpose(R) * S * R ./ w
    sv = [1, 3, 5, 7, 9, 11]; other = setdiff(1:14, sv)
    nt == 36 && (other = setdiff(other, [13, 14]))
    scale = maximum(abs, Sc)
    maximum(abs, Sc[sv, other]; init=0.0) <= 1e-11 * scale || error("SV and P column dofs do not decouple")
    Sc[sv, sv]
end

"Base shear impedance i k G of the elastic Biot half-space (k: S wavenumber, Im k >= 0)."
function base_impedance(base::Biot, omega)
    k = body_wavenumber(biot_smode(base, omega)[1])
    (k=k, Z=im * k * base.G)
end

"Column solution at one frequency (per unit control displacement)."
struct ColumnSolution
    omega::Float64
    levels::Vector{Float64}
    Ux::Vector{ComplexF64}
    Wx::Vector{ComplexF64}
    strain::Vector{ComplexF64}     # engineering shear strain gamma_xy = dUx/dy at each layer mid-depth
    A::ComplexF64                  # incident base amplitude per unit control
    control::Symbol
end

"""
    column_solve(c::BiotColumn, omega; control=:outcrop)

Assembles the reduced SV column (same Q9/Q1 element as the 2-D model), applies the compliant base and returns the
field per unit control displacement (`:outcrop`, `:within` or `:surface`).
"""
function column_solve(c::BiotColumn, omega; control::Symbol=:outcrop)
    control in (:outcrop, :within, :surface) || throw(ArgumentError("Column control must be outcrop, within or surface"))
    yb, lay = column_elements(c)
    ne = length(yb) - 1; J = 2ne + 1; n = 2J
    I_ = Int[]; J_ = Int[]; V_ = ComplexF64[]
    for e in 1:ne
        Se = column_element_sv(c.mats[lay[e]], yb[e+1], yb[e], omega; ps=c.ps)
        # local [b, m, t] -> global levels (top level of element e is 2 * e - 1, base 2 * e + 1)
        g = Int[]
        for L in (2 * e + 1, 2 * e, 2 * e - 1); push!(g, 2L - 1, 2L); end
        for j in 1:6, i in 1:6
            push!(I_, g[i]); push!(J_, g[j]); push!(V_, Se[i, j])
        end
    end
    imp = base_impedance(c.base, omega)
    push!(I_, 2J - 1); push!(J_, 2J - 1); push!(V_, -imp.Z)
    A = sparse(I_, J_, V_, n, n)
    A0 = control === :outcrop ? 0.5 + 0im : 1.0 + 0im
    f = zeros(ComplexF64, n); f[2J-1] = -2imp.Z * A0
    x = lu(A) \ f
    Ux = x[1:2:end]; Wx = x[2:2:end]
    s = control === :within ? 1 / Ux[end] : control === :surface ? 1 / Ux[1] : 1.0 + 0im
    Ux .*= s; Wx .*= s
    nl = length(c.y) - 1; strain = zeros(ComplexF64, nl)
    mid = (c.ns + 1) ÷ 2
    for i in 1:nl
        e = (i - 1) * c.ns + mid
        h = yb[e] - yb[e+1]
        strain[i] = (Ux[2 * e - 1] - Ux[2 * e + 1]) / h          # (U_top - U_bottom)/h: dUx/dy at the element centre
    end
    ColumnSolution(Float64(omega), column_levels(c), Ux, Wx, strain, A0 * s, control)
end

"Incident-field provider of the 2-D DRM: x-independent column field (quadratic in y inside each column element)."
struct ColumnField
    omega::Float64
    sol::ColumnSolution
    medium::Nothing
end
ColumnField(sol::ColumnSolution) = ColumnField(sol.omega, sol, nothing)

function field(inc::ColumnField, x, y)
    lv = inc.sol.levels; ne = (length(lv) - 1) ÷ 2
    ytop = lv[1]; ybot = lv[end]
    ybot - 1e-9 * abs(ybot) <= y <= ytop + 1e-12 || throw(ArgumentError("Point y = $y outside the column [$ybot, 0]"))
    e = 1
    while e < ne && y < lv[2 * e + 1]
        e += 1
    end
    yt, ym, yb = lv[2 * e - 1], lv[2 * e], lv[2 * e + 1]
    h = yt - yb; eta = (2y - (yt + yb)) / h
    Nb = eta * (eta - 1) / 2; Nm = 1 - eta^2; Nt = eta * (eta + 1) / 2
    dNb = (eta - 0.5) * 2 / h; dNm = -2eta * 2 / h; dNt = (eta + 0.5) * 2 / h
    u = inc.sol.Ux; w = inc.sol.Wx
    ux = Nb * u[2 * e + 1] + Nm * u[2 * e] + Nt * u[2 * e - 1]
    wx = Nb * w[2 * e + 1] + Nm * w[2 * e] + Nt * w[2 * e - 1]
    dux = dNb * u[2 * e + 1] + dNm * u[2 * e] + dNt * u[2 * e - 1]
    U = ComplexF64[ux, 0]; W = ComplexF64[wx, 0]
    gU = ComplexF64[0 dux; 0 0]
    (; U, W, gU, p=0.0im, relative=W .- U)
end

# ---------------------------------------------------------------------------------------------------------------
# Equivalent-linear iteration of the column (SHAKE-type free-field step).

"""
    column_eql(base, ylines, curves, spec; input=:acceleration, control=:outcrop, Rgamma=0.65, tol=0.02, maxit=20,
               taper=f->1, ns=1, fmax)

Strain-compatible column: layers between `ylines` (0 to the base), small-strain material `base` (G = Gmax) in every
layer and in the elastic half-space below, per-layer curves (`curves[i]`, DarendeliCurves or TableCurves). Iteration:
solve every bin of `spec` with taper > 0, synthesize the strain history at each layer mid-depth, gamma_eff =
Rgamma * max|gamma(t)|, new G/Gmax and xi from the curves; converged when the new values differ from those used by
less than `tol` (relative) in every layer. Returns the converged column (properties used in the last solve), the
iteration history and the last strain/surface histories.
"""
function column_eql(base::Biot, ylines, curves, spec::RecordSpectrum; input::Symbol=:acceleration, control::Symbol=:outcrop,
                    Rgamma::Real=0.65, tol::Real=0.02, maxit::Int=20, taper=f -> 1.0, ns::Int=1, linear::Bool=false)
    nl = length(ylines) - 1
    length(curves) == nl || throw(ArgumentError("One curve set per layer required"))
    GG = [initial_ratio(c) for c in curves]; xi = [damping_ratio(c, 0.0) for c in curves]
    history = Any[]
    bins = [k for k in 2:length(spec.f) if taper(spec.f[k]) > 0]
    local col, Hg, Hs, gmax
    converged = false
    for it in 1:maxit
        col = BiotColumn(ylines, ns, Any[EQBiot(base, GG[i] * base.G, xi[i]) for i in 1:nl], base)
        Hg = zeros(ComplexF64, length(spec.f), nl); Hs = zeros(ComplexF64, length(spec.f), 1)
        for k in bins
            s = column_solve(col, 2pi * spec.f[k]; control)
            Hg[k, :] .= s.strain; Hs[k, 1] = s.Ux[1]
        end
        gt = synthesize(Hg, spec; input, taper)
        gmax = vec(maximum(abs, gt; dims=1))
        gef = Rgamma .* gmax
        GGn = [modulus_ratio(curves[i], gef[i]) for i in 1:nl]
        xin = [damping_ratio(curves[i], gef[i]) for i in 1:nl]
        dG = maximum(abs.(GGn .- GG) ./ GG); dx = maximum(abs.(xin .- xi) ./ max.(xi, eps()))
        push!(history, (; iteration=it, max_dG=dG, max_dxi=dx, GG=copy(GG), xi=copy(xi), gamma_max=copy(gmax)))
        converged = dG < tol && dx < tol
        (linear || converged) && break
        GG, xi = GGn, xin
    end
    surf_acc = synthesize(Hs, spec; input, derivative=2, taper)[:, 1]
    # GG/xi: the properties of the last solve (those of `column`), also when maxit is reached without convergence
    (; column=col, GG=history[end].GG, xi=history[end].xi, gamma_max=gmax, history, converged, iterations=length(history),
       surface_acc=surf_acc, Hstrain=Hg, Hsurface=Hs)
end

# ---------------------------------------------------------------------------------------------------------------
# Wavelength rule for the rows of the column (and of the 2-D far-field rows that coincide with it).

"""
    wavelength_rows(ylines, G, rho, fmax; nlambda, hmax, fixed, keep=[])

Row lines (descending, 0 to the base) from a wavelength rule. `ylines`/`G`: a layered column (layer i between
ylines[i] and ylines[i+1], secant shear modulus G[i], e.g. strain-compatible); `fixed`: lines that must be kept
(descending, first 0, last the base). Every segment between consecutive fixed lines is divided uniformly into
n = ceil(L / min(hmax, lambda_min / nlambda)) rows, lambda_min = min over the layers overlapping the segment of
sqrt(G_i / rho) / fmax. Segments listed in `keep` ((top, bottom) pairs of consecutive fixed lines) instead retain the
lines of `ylines` inside them (e.g. an opening patch with its own subdivision).
"""
function wavelength_rows(ylines, G, rho, fmax; nlambda, hmax, fixed, keep=Tuple{Float64,Float64}[])
    yl = Float64.(collect(ylines)); fx = Float64.(collect(fixed))
    length(G) == length(yl) - 1 && all(<(0), diff(yl)) && all(<(0), diff(fx)) && fx[1] == 0 || throw(ArgumentError("Invalid column / fixed lines"))
    nlambda > 0 && hmax > 0 && fmax > 0 && rho > 0 || throw(ArgumentError("Invalid wavelength rule"))
    out = Float64[0.0]
    for j in 1:length(fx)-1
        top, bot = fx[j], fx[j+1]
        if any(k -> k[1] == top && k[2] == bot, keep)
            append!(out, [y for y in yl if bot < y < top]); push!(out, bot); continue
        end
        lam = Inf
        for i in 1:length(yl)-1
            # layer overlaps the segment
            min(top, yl[i]) > max(bot, yl[i+1]) && (lam = min(lam, sqrt(G[i] / rho) / fmax))
        end
        isfinite(lam) || throw(ArgumentError("Segment outside the layered column"))
        n = ceil(Int, (top - bot) / min(hmax, lam / nlambda) - 1e-9)
        append!(out, [top + (bot - top) * s / n for s in 1:n-1]); push!(out, bot)
    end
    out
end

"Elements per S wavelength at fmax of every column layer (secant G, total density rho)."
column_resolution(ylines, G, rho, fmax) = [sqrt(G[i] / rho) / fmax / (ylines[i] - ylines[i+1]) for i in 1:length(ylines)-1]

"Layered ground of a column: its layers over its base material as the half-space (for `layered_wave`)."
LayeredGround(c::BiotColumn; surface=:impermeable) = LayeredGround(-diff(c.y), vcat(c.mats, Any[c.base]); surface)
