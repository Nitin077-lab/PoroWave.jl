# Contour figures of the lined-tunnel fields (reads the Serialization files written by scripts/paper/run_fields.jl).
# Run from the repository root, in an environment with CairoMakie, LaTeXStrings and MathTeXEngine:
#   julia --project=<figure env> scripts/paper/plot_fields.jl DATADIR OUTDIR [regimes|wall|wave]
using Serialization, Statistics
include(joinpath(@__DIR__, "style.jl"))

const DATA = ARGS[1]; const OUT = ARGS[2]
load(name) = deserialize(joinpath(DATA, name * ".jls"))
getk(x, k) = x isa NamedTuple ? getproperty(x, Symbol(k)) : x[k]

"Time instant (phase) that maximises the liner thrust (compression is negative N; use the largest |N| at its sign)."
function phase_of_peak(d)
    p = getk(d.liner, "N")
    phis = range(0, 2pi; length = 721)
    phis[argmax([maximum(real.(p .* cis(-f))) for f in phis])]
end

"Concatenate the sampled elements of one material into a triangle mesh with one value per vertex."
function trimesh(d, mat, value; deform = nothing)
    pts = Point2f[]; faces = Makie.GeometryBasics.TriangleFace{Int}[]; vals = Float32[]
    for q in d.parts
        q.mat == mat && !(q.region in (:pml, :layer)) || continue
        off = length(pts)
        for (k, (x, y)) in enumerate(q.V)
            dx, dy = deform === nothing ? (0.0, 0.0) : deform(q, k)
            push!(pts, Point2f((x + dx) / d.R, (y + dy) / d.R)); push!(vals, value(q, k))
        end
        for (a, b, c) in q.T; push!(faces, Makie.GeometryBasics.TriangleFace(a + off, b + off, c + off)); end
    end
    pts, faces, vals
end

"Rigid translation of the liner (mean displacement) at phase phi; removed to show ovaling."
function liner_translation(d, phi)
    ux = Float64[]; uy = Float64[]
    for q in d.parts
        q.mat == 2 || continue
        append!(ux, real.(q.F[:, 2] .* cis(-phi))); append!(uy, real.(q.F[:, 3] .* cis(-phi)))
    end
    mean(ux), mean(uy)
end

function liner!(ax, d, phi; exaggerate = true)
    tx, ty = liner_translation(d, phi)
    umax = 0.0
    for q in d.parts
        q.mat == 2 || continue
        umax = max(umax, maximum(hypot.(real.(q.F[:, 2] .* cis(-phi)) .- tx, real.(q.F[:, 3] .* cis(-phi)) .- ty)))
    end
    s = exaggerate ? 0.12 * d.R / umax : 0.0
    def(q, k) = (s * (real(q.F[k, 2] * cis(-phi)) - tx), s * (real(q.F[k, 3] * cis(-phi)) - ty))
    pts, faces, _ = trimesh(d, 2, (q, k) -> 0f0; deform = def)
    mesh!(ax, pts, faces; color = LINERGREY, shading = NoShading, rasterize = 8)
    for q in d.parts                                                      # deformed liner edges (element boundaries on r = R, R + t)
        q.mat == 2 || continue
        n = round(Int, sqrt(length(q.V)))
        for rows in (1:n, (n * (n - 1) + 1):(n * n))
            xy = [Point2f((q.V[k][1] + def(q, k)[1]) / d.R, (q.V[k][2] + def(q, k)[2]) / d.R) for k in rows]
            r = hypot(xy[1][1], xy[1][2] + d.h / d.R)
            (abs(r - 1) < 0.02 || abs(r - 1 - d.tl / d.R) < 0.02) && lines!(ax, xy; color = :black, linewidth = 0.5)
        end
    end
    th = range(0, 2pi; length = 361); rm = (d.R + d.tl / 2) / d.R           # undeformed liner (mid-surface)
    lines!(ax, rm .* cos.(th), rm .* sin.(th) .- d.h / d.R; color = :black, linewidth = 0.4, linestyle = (:dash, :dense))
    s
end

const NPOR = 0.35                                       # production porosity (relative fluid displacement w = n (W - U))

chi_label(d) = (x = getk(d.regime, "chi_R"); e = floor(Int, log10(x)); m = round(x / 10.0^e; digits = 1);
                L"\chi_R = %$(m)\times10^{%$(e)}")
tri(fc) = reduce(hcat, [collect(f) for f in fc])

"Relative fluid displacement w = n (W - U) at phase phi, in units of the incident amplitude A."
wrel(d, q, k, phi) = (NPOR .* (q.W[k, :] .- q.F[k, 2:3])) .* cis(-phi) ./ (d.AkG / d.k / 1e7)   # A = AkG/(kG), G = 1e7 Pa

"Arrows of Re(w) on a regular set of sample points inside the window (one per bin)."
function flow_arrows!(ax, d, phi; nx = 16, ny = 10, color = :black)
    w = getk(d.case, "window"); x0, x1, y0, y1 = w[1] / d.R, w[2] / d.R, w[3] / d.R, 0.0
    best = Dict{Tuple{Int,Int},Tuple{Float64,Point2f,Vec2f}}()
    for q in d.parts
        q.mat == 1 && !(q.region in (:pml, :layer)) || continue
        for (k, (x, y)) in enumerate(q.V)
            X, Y = x / d.R, y / d.R
            (x0 + 0.3 < X < x1 - 0.3 && y0 + 0.3 < Y < y1 - 0.35) || continue
            i = clamp(floor(Int, (X - x0) / (x1 - x0) * nx), 0, nx - 1); j = clamp(floor(Int, (Y - y0) / (y1 - y0) * ny), 0, ny - 1)
            cx = x0 + (i + 0.5) * (x1 - x0) / nx; cy = y0 + (j + 0.5) * (y1 - y0) / ny
            dist = hypot(X - cx, Y - cy)
            hypot(X, Y + d.h / d.R) < 1.12 && continue
            ((X - x0) / (x1 - x0) < 0.12 && (Y - y0) / (y1 - y0) < 0.2) && continue      # keep the panel letter clear
            v = real.(wrel(d, q, k, phi))
            (!haskey(best, (i, j)) || dist < best[(i, j)][1]) && (best[(i, j)] = (dist, Point2f(X, Y), Vec2f(v[1], v[2])))
        end
    end
    pts = [b[2] for b in values(best)]; vec = [b[3] for b in values(best)]
    vmax = maximum(norm, vec); vmax > 0 || return
    L = 0.62 * (x1 - x0) / nx                                            # direction field: unit arrows (colour gives |w|)
    keep = [norm(v) > 1e-3vmax for v in vec]
    dirs = [v / norm(v) * L for v in vec[keep]]
    arrows2d!(ax, pts[keep] .- dirs ./ 2, dirs; color, shaftwidth = 0.6, tipwidth = 4.5, tiplength = 4.5, minshaftlength = 0)
end
norm(v) = sqrt(sum(abs2, v))

"""Rows = cases. Column 1: pore pressure (induced p - p_ff, or total p); column 2: relative fluid displacement |w|
with flow arrows. Common colour scales per column. Instant = sampled phase of the peak liner thrust (phase_of_peak)."""
function regime_figure(names; out = "fields_regimes", pressure = :induced, labels = nothing)
    ds = [load(nm) for nm in names]; phis = [phase_of_peak(d) for d in ds]
    P = []; Wf = []
    for (d, phi) in zip(ds, phis)
        A = d.AkG
        pv(q, k) = Float32(real((pressure === :induced ? q.F[k, 1] - q.I[k, 1] : q.F[k, 1]) * cis(-phi)) / A)
        wv(q, k) = Float32(max(norm(real.(wrel(d, q, k, phi))), 1e-12))
        push!(P, trimesh(d, 1, pv)); push!(Wf, trimesh(d, 1, wv))
    end
    pm = maximum(maximum(abs, p[3]) for p in P); wm = 1e-2; wlo = 1e-7                                   # fixed decades, common to all figures
    nr = length(ds)
    fig = Figure(size = (DOUBLE, (0.25nr + 0.085) * DOUBLE))
    local h1, h2
    for (i, d) in enumerate(ds)
        w = getk(d.case, "window"); lim = (w[1] / d.R, w[2] / d.R, w[3] / d.R, 0.0)
        for j in 1:2
            ax = Axis(fig[i + 1, j]; aspect = DataAspect(), limits = lim, xlabel = i == nr ? L"x/R" : "",
                      ylabel = j == 1 ? L"y/R" : "", xticklabelsvisible = i == nr, yticklabelsvisible = j == 1,
                      yticks = -4:1:0)
            if j == 1
                pts, fc, v = P[i]
                h1 = mesh!(ax, pts, fc; color = v, colormap = :balance, colorrange = (-pm, pm), shading = NoShading, rasterize = 8)
                tricontour!(ax, first.(pts), last.(pts), v; triangulation = tri(fc),
                            levels = filter(x -> abs(x) > 1e-6, range(-pm, pm; length = 17)), color = (:black, 0.3), linewidth = 0.3, rasterize = 8)
            else
                pts, fc, v = Wf[i]
                h2 = mesh!(ax, pts, fc; color = v, colormap = :deep, colorscale = log10, colorrange = (wlo, wm),
                           lowclip = Makie.to_colormap(:deep)[1], highclip = Makie.to_colormap(:deep)[end], shading = NoShading, rasterize = 8)
                flow_arrows!(ax, d, phis[i]; color = C.orange)
            end
            liner!(ax, d, phis[i]); hlines!(ax, 0; color = :black, linewidth = 0.8)
            poly!(ax, Rect2f(0.006, 0.012, 0.072, 0.12); space = :relative, color = :white, strokewidth = 0)
            text!(ax, 0.015, 0.03; text = "($(Char('a' + 2(i - 1) + j - 1)))", space = :relative, align = (:left, :bottom), fontsize = 8)
        end
        lab = labels === nothing ? chi_label(d) : labels[i]
        Label(fig[i + 1, 3], lab; rotation = -pi / 2, fontsize = 8, tellheight = false, padding = (0, 0, 0, 0))
    end
    plab = pressure === :induced ? L"excess pore pressure $(p-p^\mathrm{ff})/(GkA)$" : L"pore pressure $p/(GkA)$"
    Colorbar(fig[1, 1], h1; vertical = false, flipaxis = true, label = plab, width = Relative(0.7))
    Colorbar(fig[1, 2], h2; vertical = false, flipaxis = true, label = L"relative flow of water $|\mathbf{w}|/A$", width = Relative(0.7),
             ticks = (10.0 .^ (-7:-2), [L"10^{%$e}" for e in -7:-2]))
    colgap!(fig.layout, 1, 6); colgap!(fig.layout, 2, 2); rowgap!(fig.layout, 5)
    resize_to_layout!(fig)
    savefig(fig, OUT, out)
    for (nm, d, phi) in zip(names, ds, phis)
        println(nm, ": chi_R ", getk(d.regime, "chi_R"), " delta/R ", getk(d.regime, "delta_over_R"), " phase ", round(phi; digits = 3),
                " dofs ", d.ndof, " max|w|/A ", maximum(Wf[findfirst(==(nm), names)][3]))
    end
end

"Whole-domain wave figure: total and scattered vertical displacement (physical region, exterior and PML), and a zoom."
function wave_figure(name = "wave"; out = "fields_wave")
    d = load(name); phi = 0.0
    sc = maximum(abs(q.I[k, 3]) for q in d.parts for k in axes(q.I, 1) if q.mat == 1 && q.region === :interior)
    function allpts(value; regions = (:interior, :exterior, :pml))
        pts = Point2f[]; fc = Makie.GeometryBasics.TriangleFace{Int}[]; v = Float32[]
        for q in d.parts
            q.mat == 1 && q.region in regions || continue
            off = length(pts)
            for (k, (x, y)) in enumerate(q.V); push!(pts, Point2f(x / d.R, y / d.R)); push!(v, value(q, k)); end
            for (a, b, c) in q.T; push!(fc, Makie.GeometryBasics.TriangleFace(a + off, b + off, c + off)); end
        end
        pts, fc, v
    end
    tot = allpts((q, k) -> Float32(real(q.F[k, 3] * cis(-phi)) / sc); regions = (:interior, :exterior))
    layerband = allpts((q, k) -> 0f0; regions = (:layer,))
    pmlband = allpts((q, k) -> 0f0; regions = (:pml,))
    scat(q, k) = Float32(real((q.region in (:exterior, :pml) ? q.S[k, 3] : q.F[k, 3] - q.I[k, 3]) * cis(-phi)) / sc)
    sca = allpts(scat; regions = (:interior, :exterior))
    smax = maximum(abs, sca[3][[i for i in eachindex(sca[3]) if abs(sca[1][i][1]) < 20 && sca[1][i][2] > -(d.h / d.R + 20)]])
    Lx = 20.0; Ly = d.h / d.R + 20.0; a = 10.0; dd = d.h / d.R + 10.0; X = 40.0; Y = -(d.h / d.R + 40.0)
    fig = Figure(size = (DOUBLE, 0.34DOUBLE))
    bounds!(ax) = (lines!(ax, [-a, -a, a, a], [0, -dd, -dd, 0]; color = :black, linewidth = 0.5, linestyle = :dash);
                   lines!(ax, [-Lx, -Lx, Lx, Lx], [0, -Ly, -Ly, 0]; color = :black, linewidth = 0.6))
    tk = (-30:15:30, [L"-30", L"-15", L"0", L"15", L"30"])
    ax1 = Axis(fig[2, 1]; aspect = DataAspect(), limits = (-X, X, Y, 0), xlabel = L"x/R", ylabel = L"y/R", xticks = tk)
    h1 = mesh!(ax1, tot[1], tot[2]; color = tot[3], colormap = :balance, colorrange = (-1, 1), shading = NoShading, rasterize = 8)
    ax2 = Axis(fig[2, 2]; aspect = DataAspect(), limits = (-X, X, Y, 0), xlabel = L"x/R", yticklabelsvisible = false, xticks = tk)
    h2 = mesh!(ax2, sca[1], sca[2]; color = sca[3], colormap = :balance, colorrange = (-smax, smax), shading = NoShading, rasterize = 8)
    for ax in (ax1, ax2)
        mesh!(ax, layerband[1], layerband[2]; color = RGBf(0.55, 0.55, 0.55), shading = NoShading, rasterize = 8)
        mesh!(ax, pmlband[1], pmlband[2]; color = RGBf(0.88, 0.88, 0.88), shading = NoShading, rasterize = 8)
        bounds!(ax); hlines!(ax, 0; color = :black, linewidth = 0.8)
        poly!(ax, Point2f.(1.05cos.(range(0, 2pi; length = 181)), 1.05sin.(range(0, 2pi; length = 181)) .- d.h / d.R); color = :black)
    end
    for ax in (ax1, ax2)
        text!(ax, 0, -Ly - 9; text = "PML", fontsize = 7, align = (:center, :center))
        text!(ax, 0, -dd - 1.5; text = "DRM layer", fontsize = 6.5, align = (:center, :top))
    end
    ax3 = Axis(fig[2, 3]; aspect = DataAspect(), limits = (-4, 4, -6, 0), xlabel = L"x/R", yticklabelsvisible = true)
    zoom = allpts(scat; regions = (:interior,))
    h3 = mesh!(ax3, zoom[1], zoom[2]; color = zoom[3], colormap = :balance, colorrange = (-1, 1) .* maximum(abs, zoom[3]), shading = NoShading, rasterize = 8)
    hlines!(ax3, 0; color = :black, linewidth = 0.8)
    poly!(ax3, Point2f.(1.05cos.(range(0, 2pi; length = 181)), 1.05sin.(range(0, 2pi; length = 181)) .- d.h / d.R); color = LINERGREY)
    for (ax, l) in zip((ax1, ax2, ax3), "abc"); text!(ax, 0.02, 0.03; text = "($l)", space = :relative, align = (:left, :bottom), fontsize = 8); end
    Colorbar(fig[1, 1], h1; vertical = false, flipaxis = true, label = L"total $U_y/U^\mathrm{ff}_{y,\max}$", width = Relative(0.75))
    Colorbar(fig[1, 2], h2; vertical = false, flipaxis = true, label = L"scattered $U^\mathrm{s}_y/U^\mathrm{ff}_{y,\max}$", width = Relative(0.75))
    Colorbar(fig[1, 3], h3; vertical = false, flipaxis = true, label = L"scattered $U^\mathrm{s}_y/U^\mathrm{ff}_{y,\max}$, near field", width = Relative(0.9))
    colsize!(fig.layout, 1, Auto(1.0)); colsize!(fig.layout, 2, Auto(1.0)); colsize!(fig.layout, 3, Auto((8 / 6) / (2X / -Y)))
    colgap!(fig.layout, 8); rowgap!(fig.layout, 2)
    resize_to_layout!(fig)
    savefig(fig, OUT, out)
    println(name, ": chi_R ", getk(d.regime, "chi_R"), " lambda/R ", getk(d.case, "LR"), " dofs ", d.ndof, " scattered max (physical) ", smax)
end

with_theme(THEME) do
    what = length(ARGS) > 2 ? ARGS[3] : "regimes"
    what == "regimes" && regime_figure(["undrained", "transition", "drained"];
        labels = [L"$\chi_R=2.7\times10^{-4}$, $\delta/R=0.016$", L"$\chi_R=0.27$, $\delta/R=0.52$", L"$\chi_R=2.7$, $\delta/R=1.6$"])
    what == "wall" && regime_figure(["transition", "transition_drainingwall"]; out = "fields_wall_drainage",
                                    labels = ["impermeable lining", "free-draining lining"])
    what == "wave" && wave_figure()
end
