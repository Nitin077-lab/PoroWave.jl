# Protocol B(c)-2D, B(d), B(e), the free-field check of addendum 7 and the EQL demonstration: shallow lined tunnel
# (H/R = 2) in the sand, El Centro NS as outcrop motion at the base of the 20 m strain-compatible column (elastic
# half-space below), PGA 0.1 g and 0.4 g. Rows of all meshes: B_rows.json (eql_column.jl, wavelength rule, addendum 6).
# Usage: julia eql_2d.jl ff | small | demo | mesh | mesh2 | diag
# EQL_ZONE = none (default) | ramp:<b0>:<bt>: interior update weight 0 within b0 [m] of the DRM boundary (sides and
# base), cosine ramp to 1 over the next bt [m] (addendum 7); output names carry the zone tag.
include(joinpath(@__DIR__, "common.jl"))
include(joinpath(@__DIR__, "levels.jl"))
const NFFT = 4096; const MW = 6.9; const RG = P.strain_ratio(MW)
const FB = vcat(collect(0.05:0.05:3.0), collect(3.1:0.1:8.0))        # coarse solve grid of B (110 frequencies)
stepname = isempty(ARGS) ? "demo" : ARGS[1]
const ZONE = get(ENV, "EQL_ZONE", "none")
const ZTAG = ZONE == "none" ? "" : "_" * replace(ZONE, ":" => "_")

rec = elcentro()
spec0 = P.record_spectrum(rec.acc, rec.dt; N=NFFT)
pga_proc = maximum(abs, processed_record(rec.acc, rec.dt; N=NFFT))
scaled(target_g) = P.RecordSpectrum(spec0.dt, spec0.N, spec0.nt, spec0.f, spec0.X .* (target_g * 9.80665 / pga_proc))
sand = eql_sand(kD=parse(Float64, get(ENV, "EQL_SAND_KD", "1e-4")))   # default unchanged; revision R1 option
liner = reference_liner(sand)
meshkw(level; R=R0, box=BOX) = level_kw(level; R, yrows=load_rows(level), box)
curve_at(m, z) = DarendeliCurves(; sigma_m=P.geostatic_mean_stress(m, z))

"Update weights of the interior soil elements (nothing = plain update everywhere)."
function zone_weights(md)
    ZONE == "none" && return nothing
    parts = split(ZONE, ":"); parts[1] == "ramp" && length(parts) == 3 || error("EQL_ZONE must be none or ramp:<b0>:<bt>")
    b0 = parse(Float64, parts[2]); bt = parse(Float64, parts[3])
    [begin d = P.drm_distance(md, e); d <= b0 ? 0.0 : d >= b0 + bt ? 1.0 : 0.5 - 0.5cos(pi * (d - b0) / bt) end for e in md.soil_int]
end

"Strain-compatible column on the rows of the model mesh (or the small-strain column with linear=true)."
function model_column(md, sp; linear=false)
    yl = P.mesh_ylines(md); nl = length(yl) - 1
    zmid = [-(yl[i] + yl[i+1]) / 2 for i in 1:nl]
    r = P.column_eql(sand, yl, [curve_at(sand, z) for z in zmid], sp; input=:acceleration, control=:outcrop, Rgamma=RG,
                     tol=0.02, maxit=20, taper=eq_taper, linear)
    r, zmid
end
interior_curves(md) = (i -> curve_at(sand, -P.centroid(md.mesh, md.soil_int[i])[2]))

function run_eql(md, sp; linear=false, init=:row, fgrid=FB, verbose=true, weight=zone_weights(md))
    colr, _ = model_column(md, sp; linear)
    t0 = time()
    r = P.eql_tunnel(md, colr.column, interior_curves(md), sp, fgrid; input=:acceleration, control=:outcrop, Rgamma=RG, tol=0.02,
                     maxit=20, taper=eq_taper, linear, verbose, init, weight, transfer=par_transfer)
    (; r, colr, seconds=time() - t0)
end

"Elements per S wavelength at FMAX_B of the rows of a converged column, outside the opening patch and in it."
function row_resolution(colr)
    yl = colr.column.y; res = P.column_resolution(yl, colr.GG .* sand.G, P.density(sand), FMAX_B)
    inp = [-H0 - 1.3R0 < (yl[i] + yl[i+1]) / 2 < -H0 + 1.3R0 for i in 1:length(yl)-1]
    Dict("rows" => length(yl) - 1, "min_el_per_lambda_outside_patch" => minimum(res[.!inp]), "min_el_per_lambda_patch" => minimum(res[inp]))
end

"Peaks over theta and t of N, M, p and the histories at the peak angles."
function tunnel_peaks(r, sp; fgrid=FB)
    lay = r.layout
    Hb = P.interpolate_tf(fgrid, r.H, sp)
    Y = P.synthesize(Hb[:, 1:lay.p[end]], sp; input=:acceleration, taper=eq_taper)
    res = Dict{String,Any}(); hist = Dict{String,Vector{Float64}}()
    for (q, rr, th) in (("N", lay.N, lay.theta), ("M", lay.M, lay.theta), ("p", lay.p, lay.theta_wall))
        A = Y[:, rr]; i = argmax(abs.(A)); it, jt = Tuple(CartesianIndices(A)[i])
        res[q] = Dict("peak" => abs(A[i]), "signed" => A[i], "time" => (it - 1) * sp.dt, "theta" => th[jt])
        hist[q] = A[:, jt]
    end
    res, hist
end

function gfield_csv(name, md, r)
    xy = [P.centroid(md.mesh, e) for e in md.soil_int]
    g = r.history[end].gamma_max
    save_csv(name, ["x", "y", "G_over_Gmax", "xi", "gamma_max"], [first.(xy), last.(xy), r.GG, r.xi, g])
end

"Indices (in md.soil_int) of the elements nearest to the tracked points."
tracked(md, pts) = [argmin([hypot(P.centroid(md.mesh, e)[1] - p[1], P.centroid(md.mesh, e)[2] - p[2]) for e in md.soil_int]) for p in pts]
const TRACK = [(-7.7, -0.2), (-6.0, -0.3), (-4.0, -0.3), (0.0, -0.3), (0.0, -1.8), (-7.7, -6.0), (-7.7, -11.5), (0.0, -11.5)]
track_history(md, r) = (ix = tracked(md, TRACK);
    Dict("points" => TRACK, "centroids" => [P.centroid(md.mesh, md.soil_int[i]) for i in ix],
         "GG_per_iteration" => [[h.GG[i] for h in r.history] for i in ix], "gamma_per_iteration" => [[h.gamma_max[i] for h in r.history] for i in ix]))

"Column row of each interior soil element."
rows_of(md, col) = [P.layer_index(col.y, P.centroid(md.mesh, e)[2]) for e in md.soil_int]

"2-D element strains and implied G/Gmax vs the column (same state): max relative differences."
function vs_column(md, gam2d, colgam, col)
    ri = rows_of(md, col); cur = interior_curves(md)
    eg = [abs(gam2d[i] / colgam[ri[i]] - 1) for i in eachindex(gam2d)]
    G2 = [P.modulus_ratio(cur(i), RG * gam2d[i]) for i in eachindex(gam2d)]
    Gc = [P.modulus_ratio(cur(i), RG * colgam[ri[i]]) for i in eachindex(gam2d)]
    eG = abs.(G2 .- Gc) ./ Gc
    dist = [P.drm_distance(md, e) for e in md.soil_int]; ys = [P.centroid(md.mesh, e)[2] for e in md.soil_int]
    edge = findall(dist .< 1.0); surf = findall(ys .> -1.0)
    xs = [P.centroid(md.mesh, e)[1] for e in md.soil_int]
    top = maximum(ys); toprow = findall(abs.(ys .- top) .< 1e-9)
    bins = [(0, 4), (4, 8), (8, 12), (12, 14), (14, 100)]
    bx = Dict("$(a)-$(b)" => (q = [i for i in toprow if a <= abs(xs[i]) < b]; isempty(q) ? NaN : maximum(eg[q])) for (a, b) in bins)
    bG = Dict("$(a)-$(b)" => (q = [i for i in toprow if a <= abs(xs[i]) < b]; isempty(q) ? NaN : maximum(eG[q])) for (a, b) in bins)
    Dict("max_rel_gamma" => maximum(eg), "max_rel_GG" => maximum(eG), "top_row_depth" => -top,
         "top_row_rel_gamma_by_absx" => bx, "top_row_rel_GG_by_absx" => bG, "max_rel_gamma_next_to_drm" => maximum(eg[edge]),
         "max_rel_gamma_near_surface" => maximum(eg[surf]), "elements" => length(eg), "worst_element_centroid" => P.centroid(md.mesh, md.soil_int[argmax(eg)]))
end

@everywhere function _diag_row(md, incfun, f, dofs, mbe)
    w = 2pi * f; inc = incfun(w)
    x = PoroWave.fd_solve(md, w, inc; max_backward_error=mbe)
    (PoroWave.fd_observe(md, x, inc; strains=true), x[dofs])
end

out = Dict{String,Any}("step" => stepname, "zone" => ZONE, "Rgamma" => RG, "freq_grid" => FB, "workers" => NWORKERS,
                       "sand" => Dict("Gmax" => sand.G, "n" => sand.n, "kD" => sand.kD, "nu" => sand.nu))
if stepname == "ff"
    # free-field box with the column DRM field: both backends give backward errors of 1.0-1.3e-9 at some
    # frequencies; acceptance relaxed to 1e-8 for this step (protocol addendum 4)
    P.FD_MAX_BACKWARD_ERROR[] = parse(Float64, get(ENV, "EQL_FF_LIMIT", "1e-8"))   # 1e-9 with EQL_RELATIVE=1 (Phase 1 rerun)
    # revision R1: EQL_FF_LEVEL (default 0), EQL_FF_PGA (default 0.4), EQL_FF_QUICK=1: only check (i) at the converged
    # column state (one 2-D solve with the column properties), with the top-row errors by |x|
    FFL = parse(Int, get(ENV, "EQL_FF_LEVEL", "0")); sp = scaled(parse(Float64, get(ENV, "EQL_FF_PGA", "0.4")))
    # same rows as the tunnel mesh of the level (B_rows.json), no opening
    md = P.fd_model(; soil=sand, meshkw=meshkw(FFL; R=0.0), hydraulics=Dict(:surface => IMPERMEABLE),
                    surface_x=[0.0, -4.0, 4.0], points=[(0.0, -4.0)])
    if get(ENV, "EQL_FF_QUICK", "0") == "1"
        t0 = time()
        colr, _ = model_column(md, sp)
        r1 = P.eql_tunnel(md, colr.column, interior_curves(md), sp, FB; input=:acceleration, control=:outcrop, Rgamma=RG, tol=0.02,
                          maxit=1, taper=eq_taper, linear=true, verbose=false, init=:row, weight=nothing, transfer=par_transfer)
        ca = vs_column(md, r1.history[1].gamma_max, colr.gamma_max, colr.column)
        colr.converged || error("free-field column did not converge")
        out["check_i_quick"] = Dict("level" => FFL, "converged_state" => ca, "seconds" => time() - t0, "dofs" => size(md.T, 2),
                                    "column_converged" => colr.converged)
        @printf("FF level %d: column converged %s; max rel gamma %.3e (G %.3e); top row (depth %.2f m) rel gamma by |x| %s; rel G %s; next to DRM %.3e; worst at %s (%.0f s)\n",
                FFL, colr.converged, ca["max_rel_gamma"], ca["max_rel_GG"], ca["top_row_depth"], string(ca["top_row_rel_gamma_by_absx"]),
                string(ca["top_row_rel_GG_by_absx"]), ca["max_rel_gamma_next_to_drm"], string(ca["worst_element_centroid"]), time() - t0)
        save("FF_quick_L$(FFL)_pga" * replace(get(ENV, "EQL_FF_PGA", "0.4"), "." => "p") * "_kd" * get(ENV, "EQL_SAND_KD", "1e-4"), out)
        exit(0)
    end
    t0 = time()
    e = run_eql(md, sp)
    lay = e.r.layout
    Hb = P.interpolate_tf(FB, e.r.H, sp)
    Y2 = P.synthesize(Hb[:, lay.surf], sp; input=:acceleration, derivative=2, taper=eq_taper)
    Yd = P.synthesize(Hb[:, lay.pts], sp; input=:acceleration, taper=eq_taper)
    col = e.colr.column
    yn = md.mesh.X[2, md.pts[1]]
    Hc = permutedims(reduce(hcat, [begin s = P.column_solve(col, 2pi * f; control=:outcrop); cf = P.ColumnField(s)
                                     ComplexF64[s.Ux[1], P.field(cf, 0.0, yn).U[1]] end for f in FB]))
    Hcb = P.interpolate_tf(FB, Hc, sp)
    Yc = P.synthesize(Hcb[:, 1:1], sp; input=:acceleration, derivative=2, taper=eq_taper)
    Ycd = P.synthesize(Hcb[:, 2:2], sp; input=:acceleration, taper=eq_taper)
    err = [hist_err(Y2[:, j], Yc[:, 1]) for j in axes(Y2, 2)]
    errd = hist_err(Yd[:, 1], Ycd[:, 1])
    out["B(d)"] = Dict("surface_acc_error" => err, "depth_Ux_error" => errd, "depth_node_y" => yn, "iterations_2d" => e.r.iterations,
                       "column_iterations" => e.colr.iterations, "converged" => e.r.converged,
                       "column_peak_surface_acc_g" => maximum(abs, Yc) / 9.80665, "pass" => all(<=(0.01), err) && errd <= 0.01,
                       "seconds" => time() - t0, "dofs" => size(md.T, 2), "rows" => row_resolution(e.colr))
    @printf("B(d) free field: surface acc errors %s, Ux(-4) %.2e, 2-D iterations %d\n", string(round.(err; sigdigits=3)), errd, e.r.iterations)
    # addendum 7 check (i): every interior element (incl. next to the DRM boundary and the surface) reproduces the
    # column strain and the implied G/Gmax, (a) at the converged 0.4 g column state, (b) at the small-strain state
    ca = vs_column(md, e.r.history[1].gamma_max, e.colr.gamma_max, col)
    el = run_eql(md, sp; linear=true, init=:row)          # small-strain column, interior = its rows
    cb = vs_column(md, el.r.history[1].gamma_max, el.colr.history[1].gamma_max, el.colr.column)
    out["check_i"] = Dict("converged_state" => ca, "small_strain_state" => cb, "final_GG_vs_column" =>
                          maximum(abs.(e.r.GG .- [e.colr.GG[i] for i in rows_of(md, col)]) ./ [e.colr.GG[i] for i in rows_of(md, col)]),
                          "pass" => max(ca["max_rel_gamma"], ca["max_rel_GG"], cb["max_rel_gamma"], cb["max_rel_GG"]) <= 0.01)
    @printf("check (i): converged state gamma %.2e G %.2e; small-strain state gamma %.2e G %.2e\n", ca["max_rel_gamma"], ca["max_rel_GG"],
            cb["max_rel_gamma"], cb["max_rel_GG"])
elseif stepname == "small"
    # B(c) 2-D: tiny input (1e-9 g) EQL vs linear small-strain, coarse grid 0.1 Hz (same grid in both)
    fg = vcat(collect(0.05:0.1:7.95), 8.0)
    sp = scaled(1e-9)
    md = P.fd_model(; soil=sand, liner, meshkw=meshkw(0))
    el = run_eql(md, sp; linear=true, init=:small_strain, fgrid=fg)
    ee = run_eql(md, sp; init=:row, fgrid=fg)
    pl, _ = tunnel_peaks(el.r, sp; fgrid=fg); pe, _ = tunnel_peaks(ee.r, sp; fgrid=fg)
    d = Dict(q => abs(pe[q]["peak"] - pl[q]["peak"]) / pl[q]["peak"] for q in ("N", "M", "p"))
    hl = P.synthesize(P.interpolate_tf(fg, el.r.H[:, 1:el.r.layout.p[end]], sp), sp; input=:acceleration, taper=eq_taper)
    he = P.synthesize(P.interpolate_tf(fg, ee.r.H[:, 1:ee.r.layout.p[end]], sp), sp; input=:acceleration, taper=eq_taper)
    lay = el.r.layout
    dh = Dict(q => maximum(abs.(he[:, rr] .- hl[:, rr])) / maximum(abs, hl[:, rr]) for (q, rr) in (("N", lay.N), ("M", lay.M), ("p", lay.p)))
    out["B(c) 2D"] = Dict("peak_rel_diff" => d, "history_rel_diff" => dh, "eql_iterations" => ee.r.iterations,
                          "max_gamma" => maximum(ee.r.history[end].gamma_max), "pass" => all(<=(1e-6), values(dh)))
    @printf("B(c) 2-D: EQL %d iterations; history rel diff %s\n", ee.r.iterations, string(dh))
elseif stepname in ("demo", "mesh", "mesh2")
    level = stepname == "demo" ? 0 : stepname == "mesh" ? 1 : 2
    md = P.fd_model(; soil=sand, liner, meshkw=meshkw(level), surface_x=[0.0, 7.2, -7.2])
    w = zone_weights(md)
    out["elements"] = size(md.mesh.E, 2); out["dofs"] = size(md.T, 2); out["interior_soil_elements"] = length(md.soil_int)
    out["iterated_elements"] = w === nothing ? length(md.soil_int) : count(>(0), w)
    @printf("level %d: %d elements, %d dofs, %d interior soil elements (%d iterated), zone %s, %d workers\n", level, size(md.mesh.E, 2),
            size(md.T, 2), length(md.soil_int), out["iterated_elements"], ZONE, NWORKERS)
    targets = stepname == "demo" ? (0.1, 0.4) : (0.4,)
    # linear (small strain) once: results scale with the input
    if stepname == "demo"
        sp1 = scaled(1.0)
        el = run_eql(md, sp1; linear=true, init=:small_strain)
        lin1, _ = tunnel_peaks(el.r, sp1)
        out["linear_per_g"] = lin1; out["linear_seconds"] = el.seconds
        @printf("linear: peak N %.4g, M %.4g, p %.4g per g (%.0f s)\n", lin1["N"]["peak"], lin1["M"]["peak"], lin1["p"]["peak"], el.seconds)
    end
    for target in targets
        sp = scaled(target)
        init = :row
        if stepname != "demo"
            # start values transferred from the converged field of the previous level (nearest centroid; addendum 2)
            A0 = [parse.(Float64, split(l, ",")) for l in readlines(joinpath(OUT, "B_Gfield_L$(level-1)_$(target)g$(ZTAG).csv"))[2:end]]
            xy0 = [(a[1], a[2]) for a in A0]
            nn = [argmin([hypot(c[1] - q[1], c[2] - q[2]) for q in xy0]) for c in (P.centroid(md.mesh, e) for e in md.soil_int)]
            init = (GG=[A0[j][3] for j in nn], xi=[A0[j][4] for j in nn])
        end
        e = run_eql(md, sp; init, weight=w)
        pk, hist = tunnel_peaks(e.r, sp)
        d = Dict{String,Any}("eql" => pk, "iterations" => e.r.iterations, "converged" => e.r.converged, "seconds" => e.seconds,
                             "column_iterations" => e.colr.iterations, "column_converged" => e.colr.converged,
                             "column_GG" => e.colr.GG, "column_gamma_max" => e.colr.gamma_max, "rows" => row_resolution(e.colr),
                             "history" => [(h.iteration, h.max_dG, h.max_dxi, h.seconds) for h in e.r.history],
                             "GG_min" => minimum(e.r.GG), "GG_max" => maximum(e.r.GG), "GG_interior_mean" => sum(e.r.GG) / length(e.r.GG),
                             "GG_min_r_le_2R" => minimum(e.r.GG[i] for i in eachindex(md.soil_int) if hypot(P.centroid(md.mesh, md.soil_int[i])[1], P.centroid(md.mesh, md.soil_int[i])[2] + H0) <= 2R0),
                             "GG_max_r_le_2R" => maximum(e.r.GG[i] for i in eachindex(md.soil_int) if hypot(P.centroid(md.mesh, md.soil_int[i])[1], P.centroid(md.mesh, md.soil_int[i])[2] + H0) <= 2R0),
                             "tracked" => track_history(md, e.r))
        if stepname == "demo"
            d["linear"] = Dict(q => Dict("peak" => out["linear_per_g"][q]["peak"] * target) for q in ("N", "M", "p"))
            d["eql_over_linear"] = Dict(q => pk[q]["peak"] / (out["linear_per_g"][q]["peak"] * target) for q in ("N", "M", "p"))
        end
        # surface motion far from the tunnel vs the column (information)
        lay = e.r.layout
        Ys = P.synthesize(P.interpolate_tf(FB, e.r.H[:, lay.surf], sp), sp; input=:acceleration, derivative=2, taper=eq_taper)
        Hc = reshape(ComplexF64[P.column_solve(e.colr.column, 2pi * f; control=:outcrop).Ux[1] for f in FB], :, 1)
        Yc = P.synthesize(P.interpolate_tf(FB, Hc, sp), sp; input=:acceleration, derivative=2, taper=eq_taper)
        d["surface_vs_column"] = [hist_err(Ys[:, j], Yc[:, 1]) for j in axes(Ys, 2)]
        d["peak_surface_acc_column_g"] = maximum(abs, Yc) / 9.80665
        @printf("PGA %.1f g: EQL %d it (column %d): peak N %.4g, M %.4g, p %.4g; G/Gmax min %.3f (%.0f s)\n", target, e.r.iterations,
                e.colr.iterations, pk["N"]["peak"], pk["M"]["peak"], pk["p"]["peak"], minimum(e.r.GG), e.seconds)
        gfield_csv("B_Gfield_L$(level)_$(target)g$(ZTAG)", md, e.r)
        t = (0:NFFT-1) .* sp.dt
        save_csv("B_histories_L$(level)_$(target)g$(ZTAG)", ["t", "N", "M", "p"], [collect(t), hist["N"], hist["M"], hist["p"]])
        if stepname == "demo" && target == 0.4
            # interpolation check of the B grid at the converged state: midpoints added
            fm = [(FB[i] + FB[i+1]) / 2 for i in 1:length(FB)-1]
            col = e.colr.column
            Hm = par_transfer(e.r.model, fm, w -> P.ColumnField(P.column_solve(col, w; control=:outcrop)); strains=true)
            ff = vcat(FB, fm); perm = sortperm(ff)
            rr = (; e.r..., H=vcat(e.r.H, Hm)[perm, :])
            pk2, _ = tunnel_peaks(rr, sp; fgrid=ff[perm])
            d["interp_check"] = Dict(q => abs(pk2[q]["peak"] - pk[q]["peak"]) / pk2[q]["peak"] for q in ("N", "M", "p"))
            @printf("  interpolation check (midpoints added): %s\n", string(d["interp_check"]))
        end
        out["$(target)g"] = d
    end
elseif stepname == "diag"
    # B(e) diagnosis (addendum 7): iteration-1 state (interior = converged 0.4 g column properties, no EQL update) on
    # levels 0 and 1, and level 0 with the exterior and PML doubled (Lx = Lpml = 32 m, same interior mesh):
    # element strain / column strain of its row; scattered displacement on the exterior side of the DRM layer
    # (sides and base) relative to the free-field displacement peak at the same depth.
    sp = scaled(0.4)
    cases = (("L0", 0, BOX), ("L1", 1, BOX), ("L0_wide", 0, (; BOX..., Lx=2BOX.Lx, Lpml=2BOX.Lpml, Npml=2LEVELS[0].Npml)))
    sel = split(get(ENV, "EQL_DIAG", "L0,L1,L0_wide"), ",")
    for (lab, level, box) in filter(c -> c[1] in sel, cases)
        t0 = time()
        md = P.fd_model(; soil=sand, liner, meshkw=meshkw(level; box))
        colr, _ = model_column(md, sp)
        col = colr.column
        mdl = P.set_layered(md, col)
        # exterior nodes of the DRM layer elements closest to the boundary (scattered-field dofs)
        lay_nodes = unique(vec(md.mesh.E[:, md.mesh.region .== :layer])); ext = [k for k in lay_nodes if !md.inint[k]]
        a = md.mesh.info[:a]; dd = md.mesh.info[:d]
        side = [k for k in ext if md.mesh.X[1, k] < -a + 1e-9 && md.mesh.X[2, k] > -dd]
        xs = maximum(md.mesh.X[1, k] for k in side); side = sort([k for k in side if md.mesh.X[1, k] == xs]; by=k -> -md.mesh.X[2, k])
        basen = [k for k in ext if md.mesh.X[2, k] < -dd + 1e-9 && abs(md.mesh.X[1, k]) < a]
        yb = maximum(md.mesh.X[2, k] for k in basen); basen = sort([k for k in basen if md.mesh.X[2, k] == yb]; by=k -> md.mesh.X[1, k])
        nodes = vcat(side, basen)
        dofs = vcat([md.dm.U[1, k] for k in nodes], [md.dm.U[2, k] for k in nodes])
        incfun(w) = P.ColumnField(P.column_solve(col, w; control=:outcrop))
        mbe = P.FD_MAX_BACKWARD_ERROR[]
        res = nprocs() == 1 ? [_diag_row(mdl, incfun, f, dofs, mbe) for f in FB] :
              pmap(f -> _diag_row(mdl, incfun, f, dofs, mbe), CachingPool(workers()), FB)
        H = permutedims(reduce(hcat, first.(res))); X = permutedims(reduce(hcat, last.(res)))
        layout = P.obs_layout(md, zeros(ComplexF64, md.dm.n))
        g2 = P.element_gamma_max(P.interpolate_tf(FB, H[:, layout.strain], sp), sp; input=:acceleration, taper=eq_taper)
        ri = rows_of(md, col); gc = [colr.gamma_max[i] for i in ri]
        xy = [P.centroid(md.mesh, e) for e in md.soil_int]; dist = [P.drm_distance(md, e) for e in md.soil_int]
        save_csv("B_diag_strain_$(lab)", ["x", "y", "drm_distance", "gamma_2d", "gamma_column", "ratio"], [first.(xy), last.(xy), dist, g2, gc, g2 ./ gc])
        Ysc = P.synthesize(P.interpolate_tf(FB, X, sp), sp; input=:acceleration, taper=eq_taper)
        nn = length(nodes)
        ff = permutedims(reduce(hcat, [ComplexF64[P.field(P.ColumnField(P.column_solve(col, 2pi * f; control=:outcrop)), 0.0, md.mesh.X[2, k]).U[1] for k in nodes] for f in FB]))
        Yff = P.synthesize(P.interpolate_tf(FB, ff, sp), sp; input=:acceleration, taper=eq_taper)
        pux = vec(maximum(abs, Ysc[:, 1:nn]; dims=1)); puy = vec(maximum(abs, Ysc[:, nn+1:2nn]; dims=1)); pff = vec(maximum(abs, Yff; dims=1))
        save_csv("B_diag_scattered_$(lab)", ["x", "y", "peak_Ux_scattered", "peak_Uy_scattered", "peak_Ux_freefield"],
                 [md.mesh.X[1, nodes], md.mesh.X[2, nodes], pux, puy, pff])
        near = findall(i -> xy[i][2] > -1.5 && dist[i] < 1.0, eachindex(xy))
        out[lab] = Dict("dofs" => size(md.T, 2), "elements" => size(md.mesh.E, 2), "seconds" => time() - t0, "rows" => row_resolution(colr),
                        "max_ratio" => maximum(g2 ./ gc), "max_ratio_at" => xy[argmax(g2 ./ gc)],
                        "max_ratio_near_surface_drm" => maximum((g2 ./ gc)[near]), "gamma_near_surface_drm" => g2[near], "xy_near_surface_drm" => xy[near],
                        "max_scattered_over_freefield_side" => maximum(hypot.(pux[1:length(side)], puy[1:length(side)]) ./ pff[1:length(side)]),
                        "max_scattered_over_freefield_base" => maximum(hypot.(pux[length(side)+1:end], puy[length(side)+1:end]) ./ pff[length(side)+1:end]),
                        "scattered_side_top3" => [(md.mesh.X[2, side[i]], pux[i], puy[i], pff[i]) for i in 1:3])
        @printf("%s: max strain ratio 2-D/column %.3f at %s; near surface & DRM %.3f; scattered/free-field side %.3f base %.3f (%.0f s)\n", lab,
                out[lab]["max_ratio"], string(out[lab]["max_ratio_at"]), out[lab]["max_ratio_near_surface_drm"],
                out[lab]["max_scattered_over_freefield_side"], out[lab]["max_scattered_over_freefield_base"], time() - t0)
    end
end
out["peak_rss_gib"] = peak_rss_gib(); out["worker_peak_rss_gib"] = worker_peaks()
save("B_2d_$(stepname)$(ZTAG)" * (stepname == "diag" ? "_" * replace(get(ENV, "EQL_DIAG", "all"), "," => "_") : ""), out)
