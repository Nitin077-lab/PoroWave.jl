# Figures 2 and 4-7 of the rewritten solver paper (CairoMakie). Run with the figure environment:
#   julia --project=<figenv> figs_rewrite.jl <data dir> <out dir> meshes|verification|elcentro|practice|shapes|all
# <data dir> holds the exports of eql_fields.jl (fig_eql_full5.jls, fig_eql_std.jls), shapes_fields.jl
# (fig_shapes_hs_sv.jls, fig_shapes_ci_sv.jls), verif_export.jl (verif_*.csv) and the stored campaign records
# (verification_fe_series.json, indep_hs_drained_shear.csv, b_timedomain_histories.csv, A3_elcentro_*_histories.csv).
using CairoMakie, LaTeXStrings, MathTeXEngine, Serialization, DelimitedFiles, JSON, Printf, Statistics

const DATA = ARGS[1]; const OUTD = ARGS[2]; const WHAT = length(ARGS) > 2 ? ARGS[3] : "all"
const MM = 72 / 25.4
const W = 160MM                                          # full width
const C = (blue=colorant"#0072B2", orange=colorant"#D55E00", green=colorant"#009E73", purple=colorant"#CC79A7",
           sky=colorant"#56B4E9", black=colorant"#000000", grey=RGBf(0.45, 0.45, 0.45))
const LINC = RGBf(0.38, 0.38, 0.38)                      # lining
const REGC = Dict("interior" => RGBf(0.985, 0.835, 0.66), "layer" => RGBf(0.55, 0.55, 0.55),
                  "exterior" => RGBf(1.0, 0.955, 0.91), "pml" => RGBf(0.90, 0.90, 0.90))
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
    println("wrote ", name, "  size (mm) ", round.(Tuple(fig.scene.viewport[].widths) ./ MM; digits=1))
end
"Panel letter in the upper-left corner, on a white patch so that it stays legible over a field."
function letter!(ax, s; pos=(0.012, 0.985), patch=true)
    t = text!(ax, pos...; text="($s)", space=:relative, align=(:left, :top), fontsize=9, font=:bold,
              glowwidth=patch ? 2.5 : 0, glowcolor=(:white, 0.95))
end
csvread(f) = (A = readdlm(joinpath(DATA, f), ','; skipstart=1); h = split(readline(joinpath(DATA, f)), ','); Dict(String(h[j]) => Float64.(A[:, j]) for j in eachindex(h)))

# --------------------------------------------------------------------------------------------- mesh helpers
const Q9POLY = (1, 5, 2, 6, 3, 7, 4, 8)
"Element outline (curved edges through the mid-side nodes for 8/9-node elements)."
elpoly(X, E, e) = size(E, 1) >= 8 ? [Point2f(X[1, E[k, e]], X[2, E[k, e]]) for k in Q9POLY] : [Point2f(X[1, E[k, e]], X[2, E[k, e]]) for k in 1:4]
"Check the mid-side node convention (node 5 between corners 1 and 2)."
function check_q9(X, E)
    size(E, 1) >= 8 || return true
    e = 1; m = (X[:, E[1, e]] .+ X[:, E[2, e]]) ./ 2
    norm2 = hypot((m .- X[:, E[5, e]])...); L = hypot((X[:, E[1, e]] .- X[:, E[2, e]])...)
    norm2 < 0.2L || error("unexpected node ordering")
    true
end
inwin(p, lim) = lim[1] <= p[1] <= lim[2] && lim[3] <= p[2] <= lim[4]
elin(X, E, e, lim) = (xs = X[1, E[1:4, e]]; ys = X[2, E[1:4, e]];
    !(maximum(xs) < lim[1] || minimum(xs) > lim[2] || maximum(ys) < lim[3] || minimum(ys) > lim[4]))

"Mesh drawing: elements filled by region (lining dark), edges with an opacity that grows with the element size."
function draw_mesh!(ax, d, lim; lw=0.2, href=1.0, amin=0.05, amax=0.6)
    X = d["X"]; E = d["E"]; polys = Vector{Vector{Point2f}}(); cols = RGBf[]; segs = Point2f[]; scol = RGBAf[]
    for e in axes(E, 2)
        elin(X, E, e, lim) || continue
        pl = elpoly(X, E, e); liner = d["mat"][e] == 2
        push!(polys, pl); push!(cols, liner ? LINC : get(REGC, d["region"][e], RGBf(1, 1, 1)))
        xs = X[1, E[1:4, e]]; ys = X[2, E[1:4, e]]
        h = sqrt(max(maximum(xs) - minimum(xs), 1e-9) * max(maximum(ys) - minimum(ys), 1e-9))
        c = liner ? RGBAf(1, 1, 1, 0.55) : RGBAf(0.1, 0.1, 0.1, clamp(amin + (amax - amin) * h / href, amin, amax))
        for k in eachindex(pl)
            push!(segs, pl[k], pl[mod1(k + 1, length(pl))]); push!(scol, c, c)
        end
    end
    poly!(ax, polys; color=cols, strokewidth=0)
    linesegments!(ax, segs; color=scol, linewidth=lw)
end

"Lining (filled dark grey) and the opening (white) from the lining elements of an export."
function draw_lining!(ax, d; color=LINC)
    X = d["X"]; E = d["E"]
    polys = [elpoly(X, E, e) for e in axes(E, 2) if d["mat"][e] == 2]
    poly!(ax, polys; color=color, strokecolor=color, strokewidth=0.3)
end
"Inner boundary of the lining (opening) as a closed polygon from the export's lining elements: fill it white."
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

"Triangles of the soil elements in a window whose four corners carry a nodal value (index into `vals` via `idx`)."
function soil_triangles(d, lim, has)
    X = d["X"]; E = d["E"]; T = NTuple{3,Int}[]
    for e in axes(E, 2)
        d["mat"][e] == 1 || continue
        elin(X, E, e, lim) || continue
        c = E[1:4, e]; all(has(k) for k in c) || continue
        push!(T, (c[1], c[2], c[3])); push!(T, (c[1], c[3], c[4]))
    end
    T
end
"Filled contours (vector) of nodal values on triangles; returns the plot object."
function tri_field!(ax, d, T, vals::Dict{Int,Float64}, levels, cmap; extend=false)
    nodes = unique(vcat(first.(T), getindex.(T, 2), last.(T)))
    loc = Dict(k => i for (i, k) in enumerate(nodes))
    x = [d["X"][1, k] for k in nodes]; y = [d["X"][2, k] for k in nodes]; z = [vals[k] for k in nodes]
    tri = zeros(Int, 3, length(T))
    for (j, t) in enumerate(T); tri[:, j] .= (loc[t[1]], loc[t[2]], loc[t[3]]); end
    tricontourf!(ax, x, y, z; triangulation=tri, levels, colormap=cmap, extendlow=extend ? :auto : nothing,
                 extendhigh=extend ? :auto : nothing)
end
surface_line!(ax, lim) = lines!(ax, [lim[1], lim[2]], [0.0, 0.0]; color=:black, linewidth=1.2)

# --------------------------------------------------------------------------------------------- Fig. 2 meshes
function fig_meshes()
    dc = deserialize(joinpath(DATA, "fig_eql_full5.jls")); dh = deserialize(joinpath(DATA, "fig_shapes_hs_sv.jls"))
    check_q9(dc["X"], dc["E"]); check_q9(dh["X"], dh["E"])
    println("regions circle ", unique(dc["region"]), " horseshoe ", unique(dh["region"]))
    println("elements circle ", size(dc["E"], 2), " horseshoe ", size(dh["E"], 2))
    whole = (-32.0, 32.0, -36.0, 0.0); zoom = (-3.8, 3.8, -7.6, 0.0)
    fig = Figure(size=(W, 0.70W))
    for (r, d, lw_, cyz) in ((1, dc, 0.15, -4.0), (2, dh, 0.12, dh["center"][2]))
        ax1 = Axis(fig[r, 1]; aspect=DataAspect(), limits=whole, xlabel=r == 2 ? L"x\ \mathrm{(m)}" : "", ylabel=L"y\ \mathrm{(m)}",
                   xticks=-32:8:32, yticks=-32:8:0, xticklabelsvisible=r == 2)
        draw_mesh!(ax1, d, whole; lw=lw_, href=2.0)
        surface_line!(ax1, whole)
        # window of the close-up
        lines!(ax1, [zoom[1], zoom[2], zoom[2], zoom[1], zoom[1]], [zoom[3], zoom[3], zoom[4], zoom[4], zoom[3]]; color=:black, linewidth=0.7)
        for (x, y, s, rot) in ((-24.0, -18.0, "absorbing layer (PML)", pi / 2), (24.0, -18.0, "absorbing layer (PML)", pi / 2),
                               (0.0, -32.0, "absorbing layer (PML)", 0.0))
            text!(ax1, x, y; text=s, fontsize=8, align=(:center, :center), rotation=rot, glowwidth=2.5, glowcolor=(:white, 0.9))
        end
        text!(ax1, 12.5, -15.5; text="far field", fontsize=8, align=(:center, :center), glowwidth=2.5, glowcolor=(:white, 0.9))
        text!(ax1, 0.0, -9.5; text="near field", fontsize=8, align=(:center, :center), glowwidth=2.5, glowcolor=(:white, 0.9))
        text!(ax1, -12.4, -13.4; text="input layer", fontsize=8, align=(:right, :center), glowwidth=2.5, glowcolor=(:white, 0.9))
        lines!(ax1, [-12.0, -8.5], [-13.4, -11.5]; color=:black, linewidth=0.6)
        letter!(ax1, r == 1 ? "a" : "c")
        ax2 = Axis(fig[r, 2]; aspect=DataAspect(), limits=zoom, xlabel=r == 2 ? L"x\ \mathrm{(m)}" : "", ylabel=L"y\ \mathrm{(m)}",
                   xticks=-3:1:3, yticks=-7:1:0, xticklabelsvisible=r == 2)
        draw_mesh!(ax2, d, zoom; lw=0.22, href=0.3, amin=0.15, amax=0.7)
        opening_fill!(ax2, d)
        surface_line!(ax2, zoom)
        letter!(ax2, r == 1 ? "b" : "d")
    end
    colsize!(fig.layout, 2, Auto(0.5625)); colgap!(fig.layout, 10); rowgap!(fig.layout, 6)
    resize_to_layout!(fig)
    savefig(fig, "fig_meshes")
end

# --------------------------------------------------------------------------------------------- Fig. 4 verification
function fig_verification()
    J = JSON.parsefile(joinpath(DATA, "verification_fe_series.json"))
    fig = Figure(size=(W, 0.74W))
    ga = fig[1, 1] = GridLayout(); gb = fig[1, 2] = GridLayout(); gc = fig[2, 1] = GridLayout(); gd = fig[2, 2] = GridLayout()
    # (a) lined cavity, SV wave kR = 0.5, impermeable lining: wall pore pressure and thrust around the lining
    ax = Axis(ga[1, 1]; xlabel=L"\theta\ (^\circ)", ylabel="normalised amplitude", xticks=0:90:360, limits=(0, 360, 0, 1.42))
    cs = J["cases"]["SV_imp"]["quantities"]
    for (q, col, lab) in (("N", C.blue, L"|N|/(G|k|AR)"), ("p", C.orange, L"|p|/(G|k|A)"))
        Q = cs[q]; th = Float64.(Q["theta_deg"])
        sr = abs.(complex.(Float64.(Q["series_re"]), Float64.(Q["series_im"]))); fe = abs.(complex.(Float64.(Q["fe_re"]), Float64.(Q["fe_im"])))
        lines!(ax, th, sr; color=col, linewidth=1.1)
        ii = 1:16:length(th)
        scatter!(ax, th[ii], fe[ii]; color=:white, strokecolor=col, strokewidth=0.9, markersize=4.6)
        text!(ax, q == "N" ? 90.0 : 180.0, q == "N" ? 1.12 : 0.70; text=lab, color=col, fontsize=8, align=(:center, :bottom))
    end
    elem = [LineElement(color=:black, linewidth=1.1), MarkerElement(marker=:circle, color=:white, strokecolor=:black, strokewidth=0.9, markersize=4.6)]
    axislegend(ax, elem, ["series solution", "program"]; position=(:right, :top), labelsize=8, patchsize=(12, 6))
    letter!(ax, "a"; patch=false)
    # (b) horseshoe lining, drained ground, far-field pure shear 100 kPa: thrust and moment along the lining
    A = csvread("indep_hs_drained_shear.csv"); G = csvread("verif_hs_geometry.csv"); Jn = csvread("verif_hs_joins.csv")
    cen = (0.0, mean(G["y"]))
    # area centroid of the horseshoe = path centre used by the campaign (H = 4 m)
    cen = (0.0, -4.0)
    thb = mod.(rad2deg.(atan.(G["y"] .- cen[2], G["x"] .- cen[1])), 360); o = sortperm(thb)
    thj = mod.(rad2deg.(atan.(Jn["y"] .- cen[2], Jn["x"] .- cen[1])), 360)
    axn = Axis(gb[1, 1]; ylabel=L"N\ \mathrm{(kN/m)}", xticks=0:90:360, limits=(0, 360, nothing, nothing), xticklabelsvisible=false)
    axm = Axis(gb[2, 1]; xlabel=L"\theta\ (^\circ)", ylabel=L"M\ \mathrm{(kN\,m/m)}", xticks=0:90:360, limits=(0, 360, nothing, nothing))
    for (axq, pw, ind, sc) in ((axn, "N_PW", "N_ind", 1e-3), (axm, "M_PW", "M_ind", 1e-3))
        vlines!(axq, thj; color=(:black, 0.35), linewidth=0.5, linestyle=:dot)
        lines!(axq, thb[o], A[ind][o] .* sc; color=C.blue, linewidth=1.1)
        ii = o[1:12:end]
        scatter!(axq, thb[ii], A[pw][ii] .* sc; color=:white, strokecolor=C.blue, strokewidth=0.9, markersize=4.2)
    end
    elb = [LineElement(color=C.blue, linewidth=1.1), MarkerElement(marker=:circle, color=:white, strokecolor=C.blue, strokewidth=0.9, markersize=4.2)]
    axislegend(axm, elb, ["independent code", "program"]; position=(:left, :bottom), labelsize=8, patchsize=(12, 6))
    rowgap!(gb, 3)
    letter!(axn, "b"; patch=false)
    # (c) unlined elliptical opening (a = 2 m, b = 1 m), uniaxial vertical stress: wall hoop stress vs Inglis
    I = csvread("verif_inglis.csv")
    thc = mod.(rad2deg.(atan.(I["y"], I["x"])), 360); o = sortperm(thc); s0 = 1e5
    axc = Axis(gc[1, 1]; xlabel=L"\theta\ (^\circ)", ylabel=L"\sigma_{\theta\theta}/\sigma_0", xticks=0:90:360, limits=(0, 360, nothing, nothing))
    hlines!(axc, [0.0]; color=(:black, 0.3), linewidth=0.5)
    lines!(axc, thc[o], I["hoop_exact"][o] ./ s0; color=C.blue, linewidth=1.1)
    ii = o[1:12:end]
    scatter!(axc, thc[ii], I["hoop_fe"][ii] ./ s0; color=:white, strokecolor=C.blue, strokewidth=0.9, markersize=4.2)
    elc = [LineElement(color=C.blue, linewidth=1.1), MarkerElement(marker=:circle, color=:white, strokecolor=C.blue, strokewidth=0.9, markersize=4.2)]
    axislegend(axc, elc, ["Inglis (exact)", "program"]; position=(0.14, 0.32), labelsize=8, patchsize=(12, 6))
    letter!(axc, "c"; patch=false)
    # (d) lined tunnel, Ricker pulse: frequency superposition vs the program's time stepping (HHT)
    B = csvread("b_timedomain_histories.csv")
    t = B["t"]; keep = t .<= 6.0
    axd1 = Axis(gd[1, 1]; ylabel=L"N/|N|_{\max}", limits=(0, 6, -1.15, 1.15), xticklabelsvisible=false, yticks=-1:0.5:1)
    axd2 = Axis(gd[2, 1]; xlabel=L"t\ \mathrm{(s)}", ylabel=L"p/|p|_{\max}", limits=(0, 6, -1.15, 1.15), yticks=-1:0.5:1)
    for (axq, fs, td) in ((axd1, "N_fs", "N_td"), (axd2, "p_fs", "p_td"))
        pk = maximum(abs, B[fs])
        hlines!(axq, [0.0]; color=(:black, 0.3), linewidth=0.5)
        lines!(axq, t[keep], B[fs][keep] ./ pk; color=C.blue, linewidth=1.1)
        lines!(axq, t[keep], B[td][keep] ./ pk; color=C.orange, linewidth=1.0, linestyle=(:dash, :dense))
    end
    eld = [LineElement(color=C.blue, linewidth=1.1), LineElement(color=C.orange, linewidth=1.0, linestyle=(:dash, :dense))]
    axislegend(axd1, eld, ["frequency superposition", "time stepping (HHT)"]; position=(:right, :top), labelsize=8, patchsize=(14, 6))
    rowgap!(gd, 3)
    letter!(axd1, "d"; patch=false)
    colgap!(fig.layout, 14); rowgap!(fig.layout, 10)
    savefig(fig, "fig_verification")
end

# --------------------------------------------------------------------------------------------- Fig. 5 El Centro
function fig_elcentro()
    cases = (("A3_elcentro_kD1.0e-5_histories.csv", C.blue, :solid, L"k_D = 10^{-5}\ \mathrm{m/s}"),
             ("A3_elcentro_kD0.001_histories.csv", C.orange, (:dash, :dense), L"k_D = 10^{-3}\ \mathrm{m/s}"))
    H = [csvread(c[1]) for c in cases]
    t = H[1]["t"]; tmax = 30.0; k = t .<= tmax
    fig = Figure(size=(W, 0.62W))
    labs = (L"a\ (g)", L"N\ \mathrm{(kN/m)}", L"M\ \mathrm{(kN\,m/m)}", L"p\ \mathrm{(kPa)}")
    qs = ("acc_input", "N", "M", "p"); sc = (1 / 9.80665, 1e-3, 1e-3, 1e-3)
    axs = Axis[]
    for (i, q) in enumerate(qs)
        ax = Axis(fig[i, 1]; ylabel=labs[i], xlabel=i == 4 ? L"t\ \mathrm{(s)}" : "", xticklabelsvisible=i == 4,
                  limits=(0, tmax, nothing, nothing), xticks=0:5:30, xminorticksvisible=true, xminorticks=IntervalsBetween(5))
        hlines!(ax, [0.0]; color=(:black, 0.3), linewidth=0.5)
        if i == 1
            lines!(ax, t[k], H[1][q][k] .* sc[i]; color=:black, linewidth=0.7)
        else
            for (j, c) in enumerate(cases)
                lines!(ax, t[k], H[j][q][k] .* sc[i]; color=c[2], linestyle=c[3], linewidth=0.75)
            end
        end
        letter!(ax, string('a' + i - 1); patch=false)
        push!(axs, ax)
    end
    linkxaxes!(axs...)
    el = [LineElement(color=c[2], linestyle=c[3], linewidth=1.0) for c in cases]
    axislegend(axs[2], el, [c[4] for c in cases]; position=(:right, :top), labelsize=8, orientation=:horizontal)
    rowgap!(fig.layout, 4)
    savefig(fig, "fig_elcentro")
end

# --------------------------------------------------------------------------------------------- Fig. 6 practice
function fig_practice()
    F = deserialize(joinpath(DATA, "fig_eql_full5.jls")); S = deserialize(joinpath(DATA, "fig_eql_std.jls"))
    lim = (-8.0, 8.0, -12.0, 0.0)
    fig = Figure()
    aw = 61MM; ah = aw * 12 / 16
    cmapG = to_colormap(:viridis)
    gcol(v) = cmapG[clamp(round(Int, v * (length(cmapG) - 1)) + 1, 1, length(cmapG))]
    pcm = Reverse(:lajolla)
    axkw(r, j) = (; aspect=DataAspect(), limits=lim, width=aw, height=ah, xlabel=r == 2 ? L"x\ \mathrm{(m)}" : "",
                   ylabel=j == 1 ? L"y\ \mathrm{(m)}" : "", xticks=-8:4:8, yticks=-12:4:0, xminorticks=-8:2:8, yminorticks=-12:2:0,
                   xminorticksvisible=true, yminorticksvisible=true, xticklabelsvisible=r == 2, yticklabelsvisible=j == 1)
    # element G/Gmax (flat colour per element; each polygon stroked in its own colour so that no seams show). The patches
    # are rasterised at 6x: as vectors, PDF viewers anti-alias the internal triangle edges of each polygon, which shows
    # as a faint X pattern where neighbouring elements have the same colour (nearly uniform G/Gmax of panel b).
    for (j, (d, letter)) in enumerate(((F, "a"), (S, "b")))
        ax = Axis(fig[1, j]; axkw(1, j)...)
        X = d["X"]; E = d["E"]; polys = Vector{Vector{Point2f}}(); cols = RGBAf[]
        for e in axes(E, 2)
            d["mat"][e] == 1 || continue
            elin(X, E, e, lim) || continue
            push!(polys, elpoly(X, E, e)); push!(cols, gcol(d["GG"][e]))
        end
        poly!(ax, polys; color=cols, strokecolor=cols, strokewidth=0.35, rasterize=6)
        draw_lining!(ax, d); opening_fill!(ax, d)
        # FIG_ZONE = "<half-width>:<depth>" draws the fully updated zone when it lies inside the window (the box of the
        # submission, 16 m wide: 4:8); the revision box (64 m wide) updates the whole window, so nothing is drawn by default
        if j == 1 && !isempty(get(ENV, "FIG_ZONE", ""))
            zh, zd = parse.(Float64, split(ENV["FIG_ZONE"], ":"))
            lines!(ax, [-zh, -zh, zh, zh], [0.0, -zd, -zd, 0.0]; color=:white, linewidth=0.9, linestyle=(:dash, :dense))
        end
        surface_line!(ax, lim)
        letter!(ax, letter)
    end
    Colorbar(fig[1, 3]; colormap=:viridis, limits=(0, 1), label=L"G/G_{\max}", ticks=0:0.2:1, height=ah)
    # largest excess pore pressure over the record at each node
    vF = Dict(k => v * 1e-3 for (k, v) in zip(F["pnodes"], F["ppeak"])); vS = Dict(k => v * 1e-3 for (k, v) in zip(S["pnodes"], S["ppeak"]))
    pmax = max(maximum(values(vF)), maximum(values(vS)))
    step = pmax > 40 ? 5.0 : 2.0
    levels = collect(0:step/2:ceil(pmax / step) * step)
    pl = nothing
    for (j, (d, v, letter)) in enumerate(((F, vF, "c"), (S, vS, "d")))
        ax = Axis(fig[2, j]; axkw(2, j)...)
        T = soil_triangles(d, (-8.3, 8.3, -12.3, 0.1), k -> haskey(v, k))
        pl = tri_field!(ax, d, T, v, levels, pcm)
        draw_lining!(ax, d); opening_fill!(ax, d); surface_line!(ax, lim)
        letter!(ax, letter)
    end
    Colorbar(fig[2, 3], pl; label=L"\max_t\,|p|\ \mathrm{(kPa)}", ticks=0:step*2:levels[end], height=ah)
    colgap!(fig.layout, 1, 14); colgap!(fig.layout, 2, 6); rowgap!(fig.layout, 16)
    resize_to_layout!(fig)
    println(@sprintf("practice: max p full %.2f kPa, standard %.2f kPa; G/Gmax full min %.3f; std min %.3f", maximum(values(vF)), maximum(values(vS)),
                     minimum(filter(isfinite, F["GG"])), minimum(filter(isfinite, S["GG"]))))
    savefig(fig, "fig_practice")
end

# --------------------------------------------------------------------------------------------- Fig. 7 shapes
function fig_shapes()
    D = [deserialize(joinpath(DATA, "fig_shapes_$(k).jls")) for k in ("hs_sv", "ci_sv")]
    R = 2.0
    lim = (-5.5, 5.5, -9.0, 0.0)
    fig = Figure()
    # one instant for both models (same incident wave and phase reference): the largest wall pore pressure of the
    # horseshoe; pressures divided by G kS A (A = 1 m incident displacement amplitude)
    pw = D[1]["p_wall"]; phi = angle(pw[argmax(abs.(pw))])
    snaps = [Dict(k => real(d["p"][k] * cis(-phi)) / (d["G"] * d["kS"]) for k in eachindex(d["p"]) if isfinite(real(d["p"][k]))) for d in D]
    pm = maximum(maximum(abs, values(s)) for s in snaps)
    lv = ceil(pm * 10) / 10; levels = collect(range(-lv, lv; length=21))
    pl = nothing
    gt = fig[1, 1] = GridLayout()
    for (j, (d, s)) in enumerate(zip(D, snaps))
        ax = Axis(gt[1, j]; aspect=DataAspect(), limits=lim, xlabel=L"x\ \mathrm{(m)}", ylabel=j == 1 ? L"y\ \mathrm{(m)}" : "",
                  xticks=-4:2:4, yticks=-8:2:0, yticklabelsvisible=j == 1, width=62MM, height=62MM * 9 / 11)
        T = soil_triangles(d, (-5.8, 5.8, -9.3, 0.1), k -> haskey(s, k))
        pl = tri_field!(ax, d, T, s, levels, Reverse(:RdBu))
        draw_lining!(ax, d); opening_fill!(ax, d); surface_line!(ax, lim)
        letter!(ax, j == 1 ? "a" : "b")
    end
    Colorbar(gt[1, 3], pl; label=L"p/(G k A)", ticks=range(-lv, lv; length=5), height=62MM * 9 / 11)
    colgap!(gt, 1, 8); colgap!(gt, 2, 6)
    # thrust and moment amplitudes along the lining
    gl = fig[2, 1] = GridLayout()
    axn = Axis(gl[1, 1]; ylabel=L"|N|/(G k A R)", xticks=0:45:360, limits=(0, 360, 0, 0.37), xticklabelsvisible=false, height=30MM)
    axm = Axis(gl[2, 1]; xlabel=L"\theta\ (^\circ)", ylabel=L"|M|/(G k A R^2)", xticks=0:45:360, limits=(0, 360, 0, nothing), height=30MM)
    sty = ((C.orange, :solid, "horseshoe"), (C.blue, (:dash, :dense), "circle"))
    for (d, st) in zip(D, sty)
        cx, cy = d["center"]; th = mod.(rad2deg.(atan.(d["y_wall"] .- cy, d["x_wall"] .- cx)), 360); o = sortperm(th)
        sc = 1 / (d["G"] * d["kS"])
        lines!(axn, th[o], abs.(d["N"][o]) .* sc ./ R; color=st[1], linestyle=st[2], linewidth=1.1, label=st[3])
        lines!(axm, th[o], abs.(d["M"][o]) .* sc ./ R^2; color=st[1], linestyle=st[2], linewidth=1.1)
        if st[3] == "horseshoe"
            ij = [argmin(abs.(d["s"] .- sj)) for sj in d["joins"]]
            tj = [mod(rad2deg(atan(d["y_wall"][i] - cy, d["x_wall"][i] - cx)), 360) for i in ij]
            vlines!(axn, tj; color=(:black, 0.35), linewidth=0.5, linestyle=:dot); vlines!(axm, tj; color=(:black, 0.35), linewidth=0.5, linestyle=:dot)
            println("horseshoe joins at theta ", round.(sort(tj); digits=1))
        end
    end
    axislegend(axn; position=(0.22, 1.0), orientation=:horizontal, labelsize=8)
    letter!(axn, "c"; patch=false); letter!(axm, "d"; patch=false)
    rowgap!(gl, 3); rowgap!(fig.layout, 8)
    resize_to_layout!(fig)
    println(@sprintf("shapes: |p| snapshot max %.3f; phase %.3f", pm, phi))
    savefig(fig, "fig_shapes")
end

with_theme(THEME) do
    WHAT in ("meshes", "all") && fig_meshes()
    WHAT in ("verification", "all") && fig_verification()
    WHAT in ("elcentro", "all") && fig_elcentro()
    WHAT in ("practice", "all") && fig_practice()
    WHAT in ("shapes", "all") && fig_shapes()
end
