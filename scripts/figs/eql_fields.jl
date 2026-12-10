# Field output for Figures 2 and 6 of the paper: El Centro NS scaled to FIG_PGA (default 0.4 g in the default
# 16 x 12 m box: Figure 2, meshes only; Figure 6 uses FIG_PGA=0.1 and CMP_BOX=32:16, a 64 x 16 m box), level-0 rows
# mesh, shallow lined tunnel (H/R = 2), impermeable lining and surface.
#   full : saturated Biot EQL with partial drainage (sand, kD = 1e-4 m/s), interior soil properties = the converged
#          2-D EQL state stored in B_Gfield_L0_0.4g_ramp_2_2.csv (zone ramp:2:2), elsewhere the kD = 1e-4 column rows.
#   full5: FULL case of the comparison with standard practice (compare_practice.jl full:1e-5:impermeable, zone ramp:2:2):
#          kD = 1e-5 m/s column and 2-D EQL iteration rerun here, the pressures of the window returned by every sweep
#          (the stored run kept no fields); peaks compared with C_full_1e-5_impermeable_L0.json.
#   std  : standard practice, undrained: total-stress EQL column (kD = 1e-8) held fixed in a Biot model with kD = 1e-7.
# No new iteration: one frequency sweep (110 frequencies) of the stored converged state, returning the pressure at every
# node of the window and the element strains. The peak N, M and wall p are recomputed and compared with the stored runs.
# The stored figure data were computed with the same solver source (an earlier tree with literal hydraulic keys in
# place of IMPERMEABLE).
# Usage (PW_SRC = repository root): EQL_OUT=<dir with B_rows.json and the G field csv> julia eql_fields.jl full|full5|std
include(joinpath(ENV["PW_SRC"], "scripts", "eql", "common.jl"))
include(joinpath(ENV["PW_SRC"], "scripts", "eql", "levels.jl"))
using DelimitedFiles, Serialization
const NFFT = 4096; const MW = 6.9; const RG = P.strain_ratio(MW)
const FB = vcat(collect(0.05:0.05:3.0), collect(3.1:0.1:8.0))
const CASE = isempty(ARGS) ? "full" : ARGS[1]
const WIN = (x=(-8.6, 8.6), y=(-12.6, 0.01))

rec = elcentro()
spec0 = P.record_spectrum(rec.acc, rec.dt; N=NFFT)
pga_proc = maximum(abs, processed_record(rec.acc, rec.dt; N=NFFT))
scaled(target_g) = P.RecordSpectrum(spec0.dt, spec0.N, spec0.nt, spec0.f, spec0.X .* (target_g * 9.80665 / pga_proc))
curve_at(m, z) = DarendeliCurves(; sigma_m=P.geostatic_mean_stress(m, z))
# FIG_PGA (default 0.4; Figure 6 uses 0.1): target PGA; FIG_REF = optional stored run (json) whose
# peaks are compared; non-default PGA or CMP_BOX tag the output names.
const PGA = parse(Float64, get(ENV, "FIG_PGA", "0.4"))
const FTAG = (PGA == 0.4 ? "" : "_pga" * replace(string(PGA), "." => "p")) * (isempty(get(ENV, "CMP_BOX", "")) ? "" : "_box_" * replace(ENV["CMP_BOX"], ":" => "_"))
const GKEY = "$(PGA)g"
function stored_peaks(file, sub)
    path = get(ENV, "FIG_REF", joinpath(OUT, file))
    isfile(path) || return Dict("N" => NaN, "M" => NaN, "p" => NaN)
    r = JSON3.read(read(path, String))[GKEY][sub]
    Dict("N" => r["N"]["peak"], "M" => r["M"]["peak"], "p" => r["p_wall"]["peak"])
end
sp = scaled(PGA)
t0 = time()

@everywhere function _fig_row(md, incfun, f, dofs, mbe)
    w = 2pi * f; inc = incfun(w)
    x = PoroWave.fd_solve(md, w, inc; max_backward_error=mbe)
    vcat(PoroWave.fd_observe(md, x, inc; strains=true), x[dofs])
end

window_dofs(md) = (X = md.mesh.X; pn = [k for k in axes(X, 2) if md.dm.P[k] > 0 && WIN.x[1] <= X[1, k] <= WIN.x[2] && WIN.y[1] <= X[2, k] <= WIN.y[2]];
                   (pn, [md.dm.P[k] for k in pn]))
rowGG(col, y) = (i = P.layer_index(col.y, y); i == 0 ? 1.0 : col.mats[i].Gsec / col.base.G)
rowxi(col, y) = (i = P.layer_index(col.y, y); i == 0 ? 0.0 : col.mats[i].xi)

if CASE == "full"
    sand = eql_sand(kD=1e-4)
    md = P.fd_model(; soil=sand, liner=reference_liner(sand), meshkw=level_kw(0; yrows=load_rows(0)), surface_x=[0.0, 7.2, -7.2])
    yl = P.mesh_ylines(md); nl = length(yl) - 1
    colr = P.column_eql(sand, yl, [curve_at(sand, -(yl[i] + yl[i+1]) / 2) for i in 1:nl], sp; input=:acceleration, control=:outcrop,
                        Rgamma=RG, tol=0.02, maxit=20, taper=eq_taper)
    col = colr.column
    A = readdlm(joinpath(OUT, "B_Gfield_L0_0.4g_ramp_2_2.csv"), ','; skipstart=1)
    size(A, 1) == length(md.soil_int) || error("G field rows $(size(A, 1)) != interior soil elements $(length(md.soil_int))")
    dc = maximum(hypot(P.centroid(md.mesh, e)[1] - A[i, 1], P.centroid(md.mesh, e)[2] - A[i, 2]) for (i, e) in enumerate(md.soil_int))
    dc < 1e-6 || error("G field centroids do not match the mesh (max distance $dc)")
    base = col.base
    interior = Any[EQBiot(base, A[i, 3] * base.G, A[i, 4]) for i in axes(A, 1)]
    mdl = P.set_layered(md, col; interior)
    gg_int = A[:, 3]; xi_int = A[:, 4]; gamma_stored = A[:, 5]
    ref = JSON3.read(read(joinpath(OUT, "B_2d_demo_ramp_2_2.json"), String))["0.4g"]["eql"]
    refpk = Dict("N" => ref["N"]["peak"], "M" => ref["M"]["peak"], "p" => ref["p"]["peak"])
elseif CASE == "full5"
    soil = eql_sand(kD=1e-5)
    md = P.fd_model(; soil, liner=reference_liner(eql_sand(kD=1e-4)), meshkw=level_kw(0; yrows=load_rows(0)),
                    hydraulics=Dict(:wall => IMPERMEABLE, :surface => IMPERMEABLE))
    yl = P.mesh_ylines(md); nl = length(yl) - 1
    colr = P.column_eql(soil, yl, [curve_at(soil, -(yl[i] + yl[i+1]) / 2) for i in 1:nl], sp; input=:acceleration, control=:outcrop,
                        Rgamma=RG, tol=0.02, maxit=20, taper=eq_taper)
    col = colr.column
    pn5, dofs5 = window_dofs(md)
    wz = [begin s = P.drm_distance(md, e); s <= 2 ? 0.0 : s >= 4 ? 1.0 : 0.5 - 0.5cos(pi * (s - 2) / 2) end for e in md.soil_int]
    mbe5 = P.FD_MAX_BACKWARD_ERROR[]
    tr5 = let d5 = dofs5, mb = mbe5
        (m, fc, incf; strains=true, verbose=false) -> permutedims(reduce(hcat, nprocs() == 1 ? [_fig_row(m, incf, f, d5, mb) for f in fc] :
                                                                     pmap(f -> _fig_row(m, incf, f, d5, mb), CachingPool(workers()), fc)))
    end
    r5 = P.eql_tunnel(md, col, i -> curve_at(soil, -P.centroid(md.mesh, md.soil_int[i])[2]), sp, FB; input=:acceleration,
                      control=:outcrop, Rgamma=RG, tol=0.02, maxit=20, taper=eq_taper, verbose=true, init=:row, weight=wz, transfer=tr5)
    @printf("2-D EQL: %d iterations, converged %s\n", r5.iterations, string(r5.converged)); flush(stdout)
    mdl = r5.model; H5 = r5.H
    gg_int = r5.GG; xi_int = r5.xi; gamma_stored = r5.history[end].gamma_max
    refpk = stored_peaks("C_full_1e-5_impermeable_L0.json", "full")
else
    ts = eql_sand(kD=1e-8); soil = eql_sand(kD=1e-7)
    md = P.fd_model(; soil, liner=reference_liner(eql_sand(kD=1e-4)), meshkw=level_kw(0; yrows=load_rows(0)),
                    hydraulics=Dict(:wall => IMPERMEABLE, :surface => IMPERMEABLE))
    yl = P.mesh_ylines(md); nl = length(yl) - 1
    c = P.column_eql(ts, yl, [curve_at(ts, -(yl[i] + yl[i+1]) / 2) for i in 1:nl], sp; input=:acceleration, control=:outcrop,
                     Rgamma=RG, tol=0.02, maxit=20, taper=eq_taper)
    col = BiotColumn(yl, 1, Any[EQBiot(soil, c.GG[i] * soil.G, c.xi[i]) for i in 1:nl], soil)
    mdl = P.set_layered(md, col)
    gg_int = [rowGG(col, P.centroid(md.mesh, e)[2]) for e in md.soil_int]; xi_int = [rowxi(col, P.centroid(md.mesh, e)[2]) for e in md.soil_int]
    gamma_stored = Float64[]
    refpk = stored_peaks("C_std_L0.json", "undrained")
end
@printf("%s: column ready (%.0f s), %d elements, %d dofs\n", CASE, time() - t0, size(md.mesh.E, 2), size(md.T, 2)); flush(stdout)

# pressure nodes in the window
X = md.mesh.X
pn, dofs = window_dofs(md)
incfun = let c = col; w -> P.ColumnField(P.column_solve(c, w; control=:outcrop)); end
mbe = P.FD_MAX_BACKWARD_ERROR[]
t1 = time()
if CASE == "full5"
    H = H5; H5 = nothing          # pressures already returned by the sweep of the converged iteration
else
    rows = nprocs() == 1 ? [_fig_row(mdl, incfun, f, dofs, mbe) for f in FB] : pmap(f -> _fig_row(mdl, incfun, f, dofs, mbe), CachingPool(workers()), FB)
    H = permutedims(reduce(hcat, rows)); rows = nothing
end
@printf("sweep: %d frequencies, %d columns (%.0f s)\n", length(FB), size(H, 2), time() - t1); flush(stdout)

lay = P.obs_layout(md, zeros(ComplexF64, md.dm.n))
n0 = size(H, 2) - length(dofs)
Hb = P.interpolate_tf(FB, H, sp); H = nothing
Y = P.synthesize(Hb[:, 1:lay.p[end]], sp; input=:acceleration, taper=eq_taper)
pk = Dict{String,Any}(); it_of = Dict{String,Int}()
for (q, rr, th) in (("N", lay.N, lay.theta), ("M", lay.M, lay.theta), ("p", lay.p, lay.theta_wall))
    Aq = Y[:, rr]; i = argmax(abs.(Aq)); it, jt = Tuple(CartesianIndices(Aq)[i])
    pk[q] = Dict("peak" => abs(Aq[i]), "time" => (it - 1) * sp.dt, "theta" => th[jt], "rel_diff_stored" => abs(abs(Aq[i]) - refpk[q]) / refpk[q])
    it_of[q] = it
end
println("peaks vs stored run: ", Dict(q => (round(pk[q]["peak"]; sigdigits=6), refpk[q], pk[q]["rel_diff_stored"]) for q in keys(pk))); flush(stdout)
gam = P.element_gamma_max(Hb[:, lay.strain], sp; input=:acceleration, taper=eq_taper)
isempty(gamma_stored) || @printf("element gamma_max vs stored: max rel diff %.3e\n", maximum(abs.(gam .- gamma_stored) ./ gamma_stored))
Yp = P.synthesize(Hb[:, n0+1:end], sp; input=:acceleration, taper=eq_taper) .* md.ps
Hb = nothing
ppeak = vec(maximum(abs, Yp; dims=1)); ptime = [(argmax(abs.(Yp[:, j])) - 1) * sp.dt for j in axes(Yp, 2)]
psnapN = Yp[it_of["N"], :]; psnapP = Yp[it_of["p"], :]
Yp = nothing

# element data of the whole mesh (corner polygons), for the field and mesh figures
ne = size(md.mesh.E, 2)
pos = Dict(e => i for (i, e) in enumerate(md.soil_int))
eGG = fill(NaN, ne); exi = fill(NaN, ne); egam = fill(NaN, ne)
for e in 1:ne
    md.mesh.mat[e] == 2 && continue
    yc = P.centroid(md.mesh, e)[2]
    if haskey(pos, e)
        eGG[e] = gg_int[pos[e]]; exi[e] = xi_int[pos[e]]; egam[e] = gam[pos[e]]
    else
        eGG[e] = rowGG(col, yc); exi[e] = rowxi(col, yc)
    end
end
wts = [begin s = P.drm_distance(md, e); s <= 2 ? 0.0 : s >= 4 ? 1.0 : 0.5 - 0.5cos(pi * (s - 2) / 2) end for e in md.soil_int]
out = Dict{String,Any}("case" => CASE, "X" => Matrix(X), "E" => Matrix(md.mesh.E), "mat" => collect(md.mesh.mat),
    "region" => String.(md.mesh.region), "GG" => eGG, "xi" => exi, "gamma" => egam, "soil_int" => md.soil_int, "zone_weight" => wts,
    "pnodes" => pn, "ppeak" => ppeak, "ptime" => ptime, "psnap_N" => psnapN, "psnap_p" => psnapP, "t_N" => (it_of["N"] - 1) * sp.dt,
    "t_p" => (it_of["p"] - 1) * sp.dt, "peaks" => pk, "column_y" => col.y, "column_GG" => [m.Gsec / col.base.G for m in col.mats],
    "info" => Dict(string(k) => v for (k, v) in md.mesh.info if v isa Union{Real,AbstractVector{<:Real}}), "R" => R0, "H" => H0, "tl" => TL,
    "seconds" => time() - t0, "peak_rss_gib" => peak_rss_gib(), "worker_peak_rss_gib" => worker_peaks(), "fd_mumps_fallbacks" => P.FD_FALLBACKS[])
serialize(joinpath(OUT, "fig_eql_$(CASE)$(FTAG).jls"), out)
save("fig_eql_$(CASE)$(FTAG)_summary", Dict("case" => CASE, "peaks" => pk, "t_N" => out["t_N"], "t_p" => out["t_p"], "ppeak_max" => maximum(ppeak),
    "seconds" => out["seconds"], "peak_rss_gib" => out["peak_rss_gib"], "worker_peak_rss_gib" => out["worker_peak_rss_gib"]))
@printf("done %s (%.0f s)\n", CASE, time() - t0)
