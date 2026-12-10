# Figures of the user guide, in the style of the paper's figures (figs_rewrite.jl: theme, colours, helpers).
#   julia --project=<figure environment> scripts/figs/guide_figures.jl <data dir> <out dir of the examples> <figure dir>
# Data: guide_export.jl; liner.json / wall.json of examples 02; histories.csv of the earthquake example.
using CairoMakie, LaTeXStrings, MathTeXEngine, Serialization, DelimitedFiles, JSON, Printf, Statistics
const DATA = ARGS[1]; const EXD = ARGS[2]; const OUTD = ARGS[3]
const MM = 72 / 25.4
const W = 160MM
const C = (blue=colorant"#000080", orange=colorant"#C00000", green=colorant"#009E73", purple=colorant"#CC79A7",
           sky=colorant"#56B4E9", black=colorant"#000000", grey=RGBf(0.45, 0.45, 0.45))
const LINC = RGBf(0.38, 0.38, 0.38)
const THEME = Theme(
    fonts=(; regular=texfont(), bold=texfont(:bold), italic=texfont(:italic)),
    fontsize=8.5, figure_padding=(2, 6, 2, 4),
    Axis=(xlabelsize=8.5, ylabelsize=8.5, xticklabelsize=8, yticklabelsize=8, xtickalign=1, ytickalign=1,
          xticksmirrored=true, yticksmirrored=true, xgridvisible=false, ygridvisible=false, spinewidth=0.6,
          xtickwidth=0.6, ytickwidth=0.6, xticksize=3, yticksize=3, xminortickalign=1, yminortickalign=1,
          xminorticksize=1.6, yminorticksize=1.6, xlabelpadding=2, ylabelpadding=3, titlevisible=false),
    Colorbar=(labelsize=8.5, ticklabelsize=8, ticksize=2.5, tickwidth=0.5, spinewidth=0.5, size=6, ticklabelpad=2,
              labelpadding=3),
    Legend=(framevisible=false, labelsize=8, patchsize=(14, 6), rowgap=0, colgap=8, padding=(0, 0, 0, 0)),
    Lines=(linewidth=1.0,))
function savefig(fig, name)
    mkpath(joinpath(OUTD, "png"))
    save(joinpath(OUTD, name * ".pdf"), fig; pt_per_unit=1)
    save(joinpath(OUTD, "png", name * ".png"), fig; px_per_unit=300 / 72)
    println("wrote ", name)
end
letter!(ax, s; pos=(0.012, 0.985), patch=true) = text!(ax, pos...; text="($s)", space=:relative, align=(:left, :top), fontsize=9,
    font=:bold, glowwidth=patch ? 2.5 : 0, glowcolor=(:white, 0.95))
const Q9POLY = (1, 5, 2, 6, 3, 7, 4, 8)
elpoly(X, E, e) = size(E, 1) >= 8 ? [Point2f(X[1, E[k, e]], X[2, E[k, e]]) for k in Q9POLY] : [Point2f(X[1, E[k, e]], X[2, E[k, e]]) for k in 1:4]
elin(X, E, e, lim) = (xs = X[1, E[1:4, e]]; ys = X[2, E[1:4, e]];
    !(maximum(xs) < lim[1] || minimum(xs) > lim[2] || maximum(ys) < lim[3] || minimum(ys) > lim[4]))
draw_lining!(ax, d; color=LINC) = poly!(ax, [elpoly(d["X"], d["E"], e) for e in axes(d["E"], 2) if d["mat"][e] == 2];
    color=color, strokecolor=color, strokewidth=0.3)
function opening_fill!(ax, d)
    X = d["X"]; E = d["E"]
    lin = [e for e in axes(E, 2) if d["mat"][e] == 2]
    cnt = Dict{Tuple{Int,Int},Int}()
    for e in lin, (a, b) in ((1, 2), (2, 3), (3, 4), (4, 1))
        k = minmax(E[a, e], E[b, e]); cnt[k] = get(cnt, k, 0) + 1
    end
    soilnodes = Set(vec(E[1:4, [e for e in axes(E, 2) if d["mat"][e] == 1]]))
    inner = [k for (k, n) in cnt if n == 1 && !(k[1] in soilnodes) && !(k[2] in soilnodes)]
    isempty(inner) && return
    c = (mean(X[1, first.(inner)]), mean(X[2, first.(inner)]))
    nodes = unique(vcat(first.(inner), last.(inner)))
    o = sortperm([atan(X[2, k] - c[2], X[1, k] - c[1]) for k in nodes])
    poly!(ax, [Point2f(X[1, k], X[2, k]) for k in nodes[o]]; color=:white, strokewidth=0)
end
function soil_triangles(d, lim, has)
    X = d["X"]; E = d["E"]; T = NTuple{3,Int}[]
    for e in axes(E, 2)
        d["mat"][e] == 1 || continue
        d["region"][e] == "pml" && continue
        elin(X, E, e, lim) || continue
        c = E[1:4, e]; all(has(k) for k in c) || continue
        push!(T, (c[1], c[2], c[3])); push!(T, (c[1], c[3], c[4]))
    end
    T
end
function tri_field!(ax, d, T, vals::Dict{Int,Float64}, levels, cmap)
    nodes = unique(vcat(first.(T), getindex.(T, 2), last.(T)))
    loc = Dict(k => i for (i, k) in enumerate(nodes))
    x = [d["X"][1, k] for k in nodes]; y = [d["X"][2, k] for k in nodes]; z = [vals[k] for k in nodes]
    tri = zeros(Int, 3, length(T))
    for (j, t) in enumerate(T); tri[:, j] .= (loc[t[1]], loc[t[2]], loc[t[3]]); end
    tricontourf!(ax, x, y, z; triangulation=tri, levels, colormap=cmap)
end
surface_line!(ax, lim) = lines!(ax, [lim[1], lim[2]], [0.0, 0.0]; color=:black, linewidth=1.2)
opening_circle!(ax, R, H) = poly!(ax, [Point2f(R * cos(t), -H + R * sin(t)) for t in range(0, 2pi; length=181)]; color=:white, strokecolor=:black, strokewidth=0.8)
cabs(d) = hypot.(Float64.(d["re"]), Float64.(d["im"]))

axfield(pos, lim; aw, xl=true, yl=true) = Axis(pos; aspect=DataAspect(), limits=lim, width=aw, height=aw * (lim[4] - lim[3]) / (lim[2] - lim[1]),
    xlabel=xl ? L"x\ \mathrm{(m)}" : "", ylabel=yl ? L"y\ \mathrm{(m)}" : "", xminorticksvisible=true, yminorticksvisible=true)

function p_panel!(fig, pos, cbpos, lim; aw)
    d = deserialize(joinpath(DATA, "guide_first_run.jls"))
    v = Dict(k => x for (k, x) in zip(d["pnodes"], d["pabs"]))
    ax = axfield(pos, lim; aw)
    T = soil_triangles(d, (lim[1] - 0.3, lim[2] + 0.3, lim[3] - 0.3, lim[4] + 0.1), k -> haskey(v, k))
    pmax = maximum(v[k] for t in T for k in t)
    pl = tri_field!(ax, d, T, v, range(0, pmax; length=21), Reverse(:lajolla))
    opening_circle!(ax, d["R"], d["H"]); surface_line!(ax, lim)
    Colorbar(cbpos, pl; label=L"|p|\ \mathrm{(Pa)}", height=aw * (lim[4] - lim[3]) / (lim[2] - lim[1]))
    ax
end
function g_panel!(fig, pos, cbpos, lim; aw)
    d = deserialize(joinpath(DATA, "guide_eq_box.jls"))
    cm = to_colormap(Reverse(:deep)); gcol(v) = cm[clamp(round(Int, v * (length(cm) - 1)) + 1, 1, length(cm))]
    ax = axfield(pos, lim; aw)
    polys = Vector{Vector{Point2f}}(); cols = RGBAf[]
    for e in axes(d["E"], 2)
        d["mat"][e] == 1 && isfinite(d["GG"][e]) && elin(d["X"], d["E"], e, lim) || continue
        push!(polys, elpoly(d["X"], d["E"], e)); push!(cols, gcol(d["GG"][e]))
    end
    poly!(ax, polys; color=cols, strokecolor=cols, strokewidth=0.35, rasterize=6)
    draw_lining!(ax, d); opening_fill!(ax, d); surface_line!(ax, lim)
    Colorbar(cbpos; colormap=Reverse(:deep), limits=(0, 1), label=L"G/G_{\max}", ticks=0:0.2:1, height=aw * (lim[4] - lim[3]) / (lim[2] - lim[1]))
    ax
end

function fig_pfield()
    fig = Figure(); p_panel!(fig, fig[1, 1], fig[1, 2], (-10.0, 10.0, -10.0, 0.0); aw=112MM)
    resize_to_layout!(fig); savefig(fig, "fig_pfield")
end
function fig_liner()
    fig = Figure(size=(W, 50MM))
    axs = [Axis(fig[2, j]; xlabel=L"\theta\ \mathrm{(deg)}", ylabel=yl, xticks=0:90:360, limits=(0, 360, 0, nothing))
           for (j, yl) in enumerate((L"|N|\ \mathrm{(kN/m)}", L"|M|\ \mathrm{(N\,m/m)}", L"|p|\ \mathrm{at\ the\ wall\ (kPa)}"))]
    for (d, lab, col, ls) in (("lined_impermeable", "impermeable liner", C.blue, :solid), ("lined_free_draining", "free-draining liner", C.orange, :dash))
        L = JSON.parsefile(joinpath(EXD, d, "liner.json")); Wl = JSON.parsefile(joinpath(EXD, d, "wall.json"))
        th = mod.(rad2deg.(Float64.(L["theta"])), 360); o = sortperm(th)
        tw = mod.(rad2deg.(Float64.(Wl["theta"])), 360); ow = sortperm(tw)
        lines!(axs[1], th[o], cabs(L["N"])[o] ./ 1e3; color=col, linestyle=ls, label=lab)
        lines!(axs[2], th[o], cabs(L["M"])[o]; color=col, linestyle=ls)
        lines!(axs[3], tw[ow], cabs(Wl["p"])[ow] ./ 1e3; color=col, linestyle=ls)
    end
    Legend(fig[1, :], axs[1]; orientation=:horizontal, tellheight=true)
    for (a, s) in zip(axs, ("a", "b", "c")); letter!(a, s; patch=false); end
    rowgap!(fig.layout, 2); savefig(fig, "fig_liner")
end
function fig_eq()
    A = readdlm(joinpath(EXD, "eq_box", "histories.csv"), ','; skipstart=1)
    fig = Figure()
    gl = fig[1, 1] = GridLayout()
    a1 = Axis(gl[1, 1]; ylabel=L"M\ \mathrm{(N\,m/m)}", width=72MM, height=26MM, xticklabelsvisible=false, limits=(0, 30, nothing, nothing))
    a2 = Axis(gl[2, 1]; ylabel=L"p\ \mathrm{(kPa)}", xlabel=L"t\ \mathrm{(s)}", width=72MM, height=26MM, limits=(0, 30, nothing, nothing))
    lines!(a1, A[:, 1], A[:, 3]; color=C.blue); lines!(a2, A[:, 1], A[:, 4] ./ 1e3; color=C.orange)
    letter!(a1, "a"; patch=false); letter!(a2, "b"; patch=false); rowgap!(gl, 4)
    lim = (-8.0, 8.0, -10.0, 0.0)
    ax = g_panel!(fig, fig[1, 2], fig[1, 3], lim; aw=58MM); letter!(ax, "c")
    resize_to_layout!(fig); savefig(fig, "fig_eq")
end
function fig_cover()
    fig = Figure(); lim = (-9.0, 9.0, -9.0, 0.0)
    a = p_panel!(fig, fig[1, 1], fig[1, 2], lim; aw=62MM); letter!(a, "a")
    b = g_panel!(fig, fig[1, 3], fig[1, 4], lim; aw=62MM); letter!(b, "b")
    resize_to_layout!(fig); savefig(fig, "fig_cover")
end
"Cover art: amplitude |p| of the pore pressure around the opening (example 1) in the near field, edge to edge, no axes,
in the colour scale of the paper's field figures (Reverse(:lajolla)); white opening with a thin outline."
function fig_cover_art()
    d = deserialize(joinpath(DATA, "guide_first_run.jls"))
    lim = (-12.0, 12.0, -12.0, 0.0)
    v = Dict(k => x for (k, x) in zip(d["pnodes"], d["pabs"]))
    fig = Figure(size=(612, 612 * (lim[4] - lim[3]) / (lim[2] - lim[1])), figure_padding=0)
    ax = Axis(fig[1, 1]; limits=lim, aspect=DataAspect()); hidedecorations!(ax); hidespines!(ax)
    T = soil_triangles(d, (lim[1] - 0.5, lim[2] + 0.5, lim[3] - 0.5, lim[4] + 0.1), k -> haskey(v, k))
    pm = 0.92 * maximum(v[k] for t in T for k in t)
    tri_field!(ax, d, T, Dict(k => min(x, pm) for (k, x) in v), range(0, pm; length=26), Reverse(:lajolla))
    poly!(ax, [Point2f(d["R"] * cos(t), -d["H"] + d["R"] * sin(t)) for t in range(0, 2pi; length=181)]; color=:white,
          strokecolor=RGBf(0.15, 0.05, 0.08), strokewidth=1.2)
    save(joinpath(OUTD, "cover_art.pdf"), fig; pt_per_unit=1); save(joinpath(OUTD, "png", "cover_art.png"), fig; px_per_unit=4)
    println("wrote cover_art")
end
"Cover lines: contour lines of Re(p) (example 1) on a transparent background for the dark cover: compression gold,
suction sky blue, opacity growing with |p|; the opening as a gold ring. Marching triangles on the corner triangles."
function fig_cover_lines()
    d = deserialize(joinpath(DATA, "guide_first_run.jls"))
    lim = (-22.0, 22.0, -24.0, 0.0)
    v = Dict(k => x for (k, x) in zip(d["pnodes"], d["pre"]))
    T = soil_triangles(d, (lim[1] - 1, lim[2] + 1, lim[3] - 1, lim[4] + 0.1), k -> haskey(v, k))
    vm = 0.6 * maximum(abs(v[k]) for t in T for k in t)
    levels = [l for l in range(-vm, vm; length=42) if abs(l) > 1e-9 * vm]
    X = d["X"]
    segs = Dict(l => Point2f[] for l in levels)
    for t in T, l in levels
        pts = Point2f[]
        for (a, b) in ((t[1], t[2]), (t[2], t[3]), (t[3], t[1]))
            fa = v[a] - l; fb = v[b] - l
            if (fa < 0) != (fb < 0)
                s = fa / (fa - fb)
                push!(pts, Point2f(X[1, a] + s * (X[1, b] - X[1, a]), X[2, a] + s * (X[2, b] - X[2, a])))
            end
        end
        length(pts) == 2 && append!(segs[l], pts)
    end
    w = 612.0; fig = Figure(size=(w, w * (lim[4] - lim[3]) / (lim[2] - lim[1])), figure_padding=0, backgroundcolor=:transparent)
    ax = Axis(fig[1, 1]; limits=lim, aspect=DataAspect(), backgroundcolor=:transparent); hidedecorations!(ax); hidespines!(ax)
    for l in levels
        isempty(segs[l]) && continue
        a = 0.30 + 0.65 * min(1.0, abs(l) / vm)
        col = l > 0 ? RGBAf(0.94, 0.76, 0.29, a) : RGBAf(0.56, 0.77, 0.92, a)
        linesegments!(ax, segs[l]; color=col, linewidth=0.55 + 0.6 * abs(l) / vm)
    end
    R = d["R"]; H = d["H"]
    lines!(ax, [Point2f(R * cos(t), -H + R * sin(t)) for t in range(0, 2pi; length=181)]; color=RGBf(0.94, 0.76, 0.29), linewidth=2.2)
    lines!(ax, [Point2f(lim[1], 0), Point2f(lim[2], 0)]; color=RGBAf(1, 1, 1, 0.9), linewidth=1.6)
    save(joinpath(OUTD, "cover_lines.pdf"), fig; pt_per_unit=1); save(joinpath(OUTD, "png", "cover_lines.png"), fig; px_per_unit=4)
    println("wrote cover_lines")
end
"Cover: the ground drawn by its own motion. Every point of a regular grid traces the ellipse of the motion that the
opening adds to the Rayleigh wave of example 1 (scattered displacement, interpolated linearly on the corner triangles);
the drawn size grows as amplitude^0.5 so that the far field stays visible, and colour and opacity grow with the
amplitude. The ground surface (total motion, exaggerated) glows; the opening is a gold ring. Transparent background."
function fig_cover_orbits()
    d = deserialize(joinpath(DATA, "guide_first_run.jls"))
    X = d["X"]; E = d["E"]; U = d["Us"]; Ut = d["U"]
    lim = (-14.0, 14.0, -20.0, 0.6)
    tris = NTuple{3,Int}[]
    for e in axes(E, 2)
        d["region"][e] == "pml" && continue
        elin(X, E, e, (lim[1] - 1, lim[2] + 1, lim[3] - 1, 0.5)) || continue
        c = E[1:4, e]; push!(tris, (c[1], c[2], c[3])); push!(tris, (c[1], c[3], c[4]))
    end
    bin = 1.0; bins = Dict{Tuple{Int,Int},Vector{Int}}()
    for (j, t) in enumerate(tris)
        xs = X[1, collect(t)]; ys = X[2, collect(t)]
        for bx in floor(Int, minimum(xs) / bin):floor(Int, maximum(xs) / bin), by in floor(Int, minimum(ys) / bin):floor(Int, maximum(ys) / bin)
            push!(get!(bins, (bx, by), Int[]), j)
        end
    end
    function interp(F, x, y)
        for j in get(bins, (floor(Int, x / bin), floor(Int, y / bin)), Int[])
            a, b, c = tris[j]
            x1, y1 = X[1, a], X[2, a]; x2, y2 = X[1, b], X[2, b]; x3, y3 = X[1, c], X[2, c]
            den = (y2 - y3) * (x1 - x3) + (x3 - x2) * (y1 - y3)
            l1 = ((y2 - y3) * (x - x3) + (x3 - x2) * (y - y3)) / den; l2 = ((y3 - y1) * (x - x3) + (x1 - x3) * (y - y3)) / den; l3 = 1 - l1 - l2
            min(l1, l2, l3) >= -1e-9 && return (l1 * F[1, a] + l2 * F[1, b] + l3 * F[1, c], l1 * F[2, a] + l2 * F[2, b] + l3 * F[2, c])
        end
        nothing
    end
    R = d["R"]; H = d["H"]; h = 0.56
    pts = [(x, y) for y in -0.40:-h:lim[3] for x in lim[1]:h:lim[2] if hypot(x, y + H) > R + 0.30]
    vals = [(p, interp(U, p...)) for p in pts]; vals = [v for v in vals if v[2] !== nothing]
    amp(u) = sqrt(abs2(u[1]) + abs2(u[2]))
    am = maximum(amp(v[2]) for v in vals)
    cmap = cgrad([colorant"#3d0f24", colorant"#8a2f55", colorant"#d0705a", colorant"#f0c14b", colorant"#fff6d8"])
    w = 612.0; fig = Figure(size=(w, w * (lim[4] - lim[3]) / (lim[2] - lim[1])), figure_padding=0, backgroundcolor=:transparent)
    ax = Axis(fig[1, 1]; limits=lim, aspect=DataAspect(), backgroundcolor=:transparent); hidedecorations!(ax); hidespines!(ax)
    ts = range(0, 2pi; length=37)
    nc = 16
    for c in 1:nc
        seg = Point2f[]
        for (p, u) in vals
            a = amp(u) / am
            clamp(ceil(Int, a^0.45 * nc), 1, nc) == c || continue
            s = 0.62h * a^0.5 / (amp(u) + eps())          # drawn semi-major axis 0.62h at the largest amplitude
            for t in ts
                z = exp(-im * t)
                push!(seg, Point2f(p[1] + s * real(u[1] * z), p[2] + s * real(u[2] * z)))
            end
            push!(seg, Point2f(NaN, NaN))
        end
        isempty(seg) && continue
        f = (c - 0.5) / nc
        lines!(ax, seg; color=(cmap[f], 0.35 + 0.65f), linewidth=0.3 + 1.1f)
    end
    # ground surface in its total motion (exaggerated) and the opening
    at = maximum(amp(u) for u in (interp(Ut, x, -0.02) for x in range(lim[1], lim[2]; length=50)) if u !== nothing)
    surf = Point2f[]
    for x in range(lim[1], lim[2]; length=400)
        u = interp(Ut, x, -0.02); u === nothing && continue
        push!(surf, Point2f(x + 0.25 * real(u[1]) / at, 0.25 * real(u[2]) / at))
    end
    lines!(ax, surf; color=(colorant"#fff6d8", 0.22), linewidth=6)
    lines!(ax, surf; color=colorant"#fff6d8", linewidth=1.6)
    ring = [Point2f(R * cos(t), -H + R * sin(t)) for t in range(0, 2pi; length=181)]
    lines!(ax, ring; color=(colorant"#f0c14b", 0.25), linewidth=9)
    lines!(ax, ring; color=colorant"#f0c14b", linewidth=2.8)
    save(joinpath(OUTD, "cover_orbits.pdf"), fig; pt_per_unit=1); save(joinpath(OUTD, "png", "cover_orbits.png"), fig; px_per_unit=3)
    println("wrote cover_orbits ", length(vals), " ellipses")
end
"Cover panel: equivalent-linear G/Gmax around the tunnel after the earthquake analysis (examples/04_earthquake,
tunnel_eql_box), edge to edge, no axes; colour scale of the guide figure (Reverse(:deep))."
function fig_cover_g()
    d = deserialize(joinpath(DATA, "guide_eq_box.jls"))
    lim = (-12.0, 12.0, -12.0, 0.0)
    cm = to_colormap(Reverse(:deep)); gcol(v) = cm[clamp(round(Int, v * (length(cm) - 1)) + 1, 1, length(cm))]
    fig = Figure(size=(480, 240), figure_padding=0, backgroundcolor=:white)
    ax = Axis(fig[1, 1]; limits=lim, aspect=DataAspect(), backgroundcolor=:white); hidedecorations!(ax); hidespines!(ax)
    polys = Vector{Vector{Point2f}}(); cols = RGBAf[]
    for e in axes(d["E"], 2)
        d["mat"][e] == 1 && isfinite(d["GG"][e]) && elin(d["X"], d["E"], e, lim) || continue
        push!(polys, elpoly(d["X"], d["E"], e)); push!(cols, gcol(d["GG"][e]))
    end
    poly!(ax, polys; color=cols, strokecolor=cols, strokewidth=0.35)
    draw_lining!(ax, d); opening_fill!(ax, d)
    save(joinpath(OUTD, "cover_g.pdf"), fig; pt_per_unit=1); save(joinpath(OUTD, "png", "cover_g.png"), fig; px_per_unit=3)
    println("wrote cover_g")
end
"Cover panel: moment and pore pressure at the liner against time (earthquake example), navy and deep red, light axes."
function fig_cover_hist()
    A = readdlm(joinpath(EXD, "eq_box", "histories.csv"), ','; skipstart=1)
    fig = Figure(size=(480, 240), figure_padding=(10, 10, 8, 8), backgroundcolor=:white)
    kw = (xgridvisible=false, ygridvisible=false, leftspinevisible=false, rightspinevisible=false, topspinevisible=false,
          yticksvisible=false, yticklabelsvisible=false, xticklabelsize=10, xlabelsize=11, ylabelsize=12, limits=(0, 30, nothing, nothing))
    a1 = Axis(fig[1, 1]; ylabel=L"M", xticklabelsvisible=false, xticksvisible=false, bottomspinevisible=false, kw...)
    a2 = Axis(fig[2, 1]; ylabel=L"p", xlabel=L"t\ \mathrm{(s)}", kw...)
    lines!(a1, A[:, 1], A[:, 3]; color=C.blue, linewidth=0.9); lines!(a2, A[:, 1], A[:, 4]; color=C.orange, linewidth=0.9)
    rowgap!(fig.layout, 2)
    save(joinpath(OUTD, "cover_hist.pdf"), fig; pt_per_unit=1); save(joinpath(OUTD, "png", "cover_hist.png"), fig; px_per_unit=3)
    println("wrote cover_hist")
end
const ONLY = split(get(ENV, "GUIDE_FIG", "pfield,liner,eq,cover,cover_art,cover_lines"), ",")
with_theme(THEME) do
    "pfield" in ONLY && fig_pfield(); "liner" in ONLY && fig_liner(); "eq" in ONLY && fig_eq()
    "cover" in ONLY && fig_cover(); "cover_art" in ONLY && fig_cover_art(); "cover_lines" in ONLY && fig_cover_lines(); "cover_orbits" in ONLY && fig_cover_orbits(); "cover_g" in ONLY && fig_cover_g(); "cover_hist" in ONLY && fig_cover_hist()
end
