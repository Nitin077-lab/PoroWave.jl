# Protocol B(a), B(b), B(c)-column: strain-compatible Biot column vs the independent Python transfer-matrix / SHAKE
# implementation (python/eql_shake.py). Rows of the column = rows of the level-0 2-D tunnel mesh (0 to -20 m), designed
# by the wavelength rule of protocol addendum 6 (scripts/eql/levels.jl); the rows of levels 0 and 1 are written to
# B_rows.json and used by eql_2d.jl.
include(joinpath(@__DIR__, "common.jl"))
include(joinpath(@__DIR__, "levels.jl"))
const NFFT = 4096; const MW = 6.9; const RG = P.strain_ratio(MW)
const PY = joinpath(@__DIR__, "..", "..", "python", "eql_shake.py")

rec = elcentro()
spec0 = P.record_spectrum(rec.acc, rec.dt; N=NFFT)
pga_proc = maximum(abs, processed_record(rec.acc, rec.dt; N=NFFT))
sand_u = eql_sand(kD=1e-8)                    # undrained limit for the comparison with total stress
scaled(target_g) = P.RecordSpectrum(spec0.dt, spec0.N, spec0.nt, spec0.f, spec0.X .* (target_g * 9.80665 / pga_proc))
curves_for(yl) = [DarendeliCurves(; sigma_m=P.geostatic_mean_stress(sand_u, -(yl[i] + yl[i+1]) / 2)) for i in 1:length(yl)-1]
col_eql(yl, sp) = P.column_eql(sand_u, yl, curves_for(yl), sp; input=:acceleration, control=:outcrop, Rgamma=RG, tol=0.02, maxit=20, taper=eq_taper)
rho_u = P.density(sand_u)

# row design (addendum 6): rows from the 0.4 g strain-compatible column, repeated until the rule holds for the
# converged column of the designed rows themselves
design = Dict{String,Any}()
rows = Dict{Int,Vector{Float64}}()
# EQL_ROW_LEVELS (default "0,1"): levels to design; the rows of other levels already in the rows file are kept.
# EQL_ROWS_ONLY=1: stop after writing the rows (no column comparison).
const ROW_LEVELS = parse.(Int, split(get(ENV, "EQL_ROW_LEVELS", "0,1"), ","))
for level in ROW_LEVELS
    L = LEVELS[level]
    yl0 = P.mesh_ylines(P.fd_model(; soil=sand_u, liner=reference_liner(sand_u), meshkw=level_kw(level)))
    fx, keep = fixed_lines(yl0)
    yl = yl0; steps = Any[]; ok = false
    for pass in 1:4
        r = col_eql(yl, scaled(0.4))
        res = P.column_resolution(yl, r.GG .* sand_u.G, rho_u, FMAX_B)
        inpatch = [keep[1][2] < (yl[i] + yl[i+1]) / 2 < keep[1][1] for i in 1:length(yl)-1]
        free = findall(.!inpatch); pat = findall(inpatch)
        push!(steps, Dict("rows" => length(yl) - 1, "column_iterations" => r.iterations,
                          "min_el_per_lambda_designed_rows" => minimum(res[free]), "min_el_per_lambda_patch_rows" => minimum(res[pat]),
                          "max_row_height_outside_patch" => maximum(yl[i] - yl[i+1] for i in free)))
        @printf("level %d pass %d: %d rows, min elements per S wavelength at %.0f Hz: outside patch %.2f, patch rows %.2f\n", level, pass,
                length(yl) - 1, FMAX_B, minimum(res[free]), minimum(res[pat]))
        # pass 1 evaluates the default rows; later passes check the rule on the designed rows with their own column
        ok = pass > 1 && all(res[i] >= L.nlambda * (1 - 1e-9) && yl[i] - yl[i+1] <= L.hmax * (1 + 1e-9) for i in free)
        ok && break
        pass == 4 && break
        yl = P.wavelength_rows(yl, r.GG .* sand_u.G, rho_u, FMAX_B; nlambda=L.nlambda, hmax=L.hmax, fixed=fx, keep)
    end
    ok || @warn "level $level: wavelength rule not met after 4 passes"
    rows[level] = yl
    design["L$level"] = Dict("rule_met" => ok, "nlambda" => L.nlambda, "hmax" => L.hmax, "fmax" => FMAX_B, "passes" => steps, "rows" => length(yl) - 1)
end
let old = isfile(rows_path()) ? Dict{String,Any}(String(k) => v for (k, v) in JSON3.read(read(rows_path(), String))) : Dict{String,Any}()
    olddesign = haskey(old, "design") ? Dict{String,Any}(String(k) => v for (k, v) in old["design"]) : Dict{String,Any}()
    for (lv, yl) in rows
        old["rows_L$lv"] = yl
    end
    merge!(olddesign, jsonable(design)); old["design"] = olddesign
    old["rule"] = "h_row <= min(hmax, sqrt(G_sc/rho)/fmax/nlambda) outside the opening patch; G_sc of the 0.4 g column"
    open(rows_path(), "w") do io
        JSON3.pretty(io, old)
    end
end
println("wrote ", rows_path())
get(ENV, "EQL_ROWS_ONLY", "0") == "1" && exit(0)
yl = haskey(rows, 0) ? rows[0] : load_rows(0); nl = length(yl) - 1
zmid = [-(yl[i] + yl[i+1]) / 2 for i in 1:nl]
curves = curves_for(yl)
@printf("column: %d layers (rows of the level-0 mesh, wavelength rule), Rgamma = %.2f\n", nl, RG)

function python(inp)
    dir = mktempdir(OUT); fi = joinpath(dir, "in.json"); fo = joinpath(dir, "out.json")
    open(fi, "w") do io; JSON3.write(io, inp); end
    t0 = time(); run(`python3 -I $PY $fi $fo`); secs = time() - t0
    r = JSON3.read(read(fo, String)); rm(dir; recursive=true); r, secs
end
base_inp(m) = Dict("h" => -diff(yl), "rho" => P.density(m), "rho_f" => m.rho_f, "Gmax" => m.G,
                   "base" => Dict("G" => m.G, "rho" => P.density(m), "xi" => 0.0), "N" => NFFT, "dt" => rec.dt, "fmax" => 8.0)

out = Dict{String,Any}("protocol" => "B(a), B(b), B(c) column", "layers" => nl, "ylines" => yl, "Rgamma" => RG, "pga_processed_raw_g" => pga_proc / 9.80665,
                       "row_design" => design)
conv = Dict{Float64,Any}()
for target in (0.1, 0.4)
    sp = scaled(target)
    t0 = time()
    r = P.column_eql(sand_u, yl, curves, sp; input=:acceleration, control=:outcrop, Rgamma=RG, tol=0.02, maxit=20, taper=eq_taper)
    secs = time() - t0
    pin = merge(base_inp(sand_u), Dict("mode" => "eql", "eql" => Dict("acc" => rec.acc .* (target * 9.80665 / pga_proc), "PI" => 0.0, "OCR" => 1.0,
        "K0" => 0.5, "freq" => 1.0, "Ncyc" => 10.0, "Rgamma" => RG, "tol" => 0.02, "maxit" => 20, "taper" => [0.05, 0.10, 7.0, 8.0], "g" => 9.81)))
    py, psecs = python(pin)
    pk_j = maximum(abs, r.surface_acc); pk_p = py.peak_surface_acc
    eg = maximum(abs.(r.gamma_max .- collect(py.gamma_max)) ./ collect(py.gamma_max))
    d = Dict("julia" => Dict("iterations" => r.iterations, "converged" => r.converged, "peak_surface_acc_g" => pk_j / 9.80665,
                             "gamma_max" => r.gamma_max, "GG" => r.GG, "xi" => r.xi, "history" => [(h.iteration, h.max_dG, h.max_dxi) for h in r.history], "seconds" => secs),
             "python" => Dict("iterations" => py.iterations, "converged" => py.converged, "peak_surface_acc_g" => pk_p / 9.80665,
                              "gamma_max" => collect(py.gamma_max), "GG" => collect(py.GG), "xi" => collect(py.xi), "seconds" => psecs),
             "rel_peak_surface_acc" => abs(pk_j - pk_p) / pk_p, "max_rel_gamma_max" => eg,
             "pass_3pct" => abs(pk_j - pk_p) / pk_p <= 0.03 && eg <= 0.03)
    @printf("PGA %.1f g: Julia %d it, peak surface %.4f g; Python %d it, %.4f g; diff %.3f %%, max gamma diff %.3f %% (%.1f s)\n",
            target, r.iterations, pk_j / 9.80665, py.iterations, pk_p / 9.80665, 100abs(pk_j - pk_p) / pk_p, 100eg, secs)
    out["B(b) $(target)g"] = d
    conv[target] = r
    save_csv("Bb_column_$(target)g_profile", ["z_mid", "gamma_max_julia", "gamma_max_python", "GG_julia", "GG_python", "xi_julia", "xi_python"],
             [zmid, r.gamma_max, collect(py.gamma_max), r.GG, collect(py.GG), r.xi, collect(py.xi)])
end

# B(a): transfer functions of the converged 0.4 g column (properties held fixed) vs the transfer-matrix solution
let r = conv[0.4], col = r.column
    sel = [k for k in 2:length(spec0.f) if spec0.f[k] <= 8.0 + 1e-12]
    Hs = zeros(ComplexF64, length(sel)); Hg = zeros(ComplexF64, length(sel), nl)
    for (i, k) in enumerate(sel)
        s = P.column_solve(col, 2pi * spec0.f[k]; control=:outcrop)
        Hs[i] = s.Ux[1]; Hg[i, :] .= s.strain
    end
    py, _ = python(merge(base_inp(sand_u), Dict("mode" => "tf", "tf" => Dict("G" => r.GG .* sand_u.G, "xi" => r.xi))))
    Hs_p = [complex(z[1], z[2]) for z in py.Hs]
    Hg_p = permutedims(reduce(hcat, [[complex(z[1], z[2]) for z in row] for row in py.Hg]))
    es = maximum(abs.(Hs .- Hs_p)) / maximum(abs, Hs_p)
    # PoroWave strain is dUx/dy (y up), the transfer-matrix strain du/dz (z down): opposite sign
    eg = [maximum(abs.(Hg[:, j] .+ Hg_p[:, j])) / maximum(abs, Hg_p[:, j]) for j in 1:nl]
    out["B(a)"] = Dict("surface_tf_error" => es, "strain_tf_error_max" => maximum(eg), "strain_tf_error" => eg, "bins" => length(sel),
                       "pass" => es <= 0.005 && maximum(eg) <= 0.005)
    @printf("B(a) column vs transfer matrix: surface TF %.2e, strain TFs max %.2e\n", es, maximum(eg))
    # information (diagnosis): band-limited strain error and the same layers with 3 elements per layer
    lo = [i for (i, k) in enumerate(sel) if spec0.f[k] <= 3.0]
    eg3 = [maximum(abs.(Hg[lo, j] .+ Hg_p[lo, j])) / maximum(abs, Hg_p[:, j]) for j in 1:nl]
    col3 = BiotColumn(col.y, 3, col.mats, col.base)
    Hg3 = zeros(ComplexF64, length(sel), nl); Hs3 = zeros(ComplexF64, length(sel))
    for (i, k) in enumerate(sel)
        s = P.column_solve(col3, 2pi * spec0.f[k]; control=:outcrop); Hg3[i, :] .= s.strain; Hs3[i] = s.Ux[1]
    end
    egr = [maximum(abs.(Hg3[:, j] .+ Hg_p[:, j])) / maximum(abs, Hg_p[:, j]) for j in 1:nl]
    jw = argmax(eg); kw = argmax(abs.(Hg[:, jw] .+ Hg_p[:, jw]))
    out["B(a) information"] = Dict("strain_tf_error_f_le_3Hz_max" => maximum(eg3), "worst_layer" => jw, "worst_layer_zmid" => -(col.y[jw] + col.y[jw+1]) / 2,
        "worst_layer_thickness" => col.y[jw] - col.y[jw+1], "worst_frequency" => spec0.f[sel[kw]],
        "ns3_strain_tf_error_max" => maximum(egr), "ns3_surface_tf_error" => maximum(abs.(Hs3 .- Hs_p)) / maximum(abs, Hs_p))
    @printf("  information: strain error f <= 3 Hz %.2e; worst layer %d (h = %.2f m) at %.2f Hz; 3 elements/layer: strain %.2e\n",
            maximum(eg3), jw, col.y[jw] - col.y[jw+1], spec0.f[sel[kw]], maximum(egr))
    save_csv("Ba_surface_tf", ["f", "abs_FE", "abs_TM", "re_FE", "im_FE", "re_TM", "im_TM"],
             [spec0.f[sel], abs.(Hs), abs.(Hs_p), real.(Hs), imag.(Hs), real.(Hs_p), imag.(Hs_p)])
end

# B(c) column: tiny input reproduces the linear small-strain solution
let target = 1e-9
    sp = scaled(target)
    re = P.column_eql(sand_u, yl, curves, sp; input=:acceleration, control=:outcrop, Rgamma=RG, tol=0.02, maxit=20, taper=eq_taper)
    rl = P.column_eql(sand_u, yl, curves, sp; input=:acceleration, control=:outcrop, Rgamma=RG, taper=eq_taper, linear=true)
    e = maximum(abs.(re.surface_acc .- rl.surface_acc)) / maximum(abs, rl.surface_acc)
    out["B(c) column"] = Dict("iterations" => re.iterations, "rel_diff_surface_acc" => e, "max_gamma" => maximum(re.gamma_max),
                              "max_dGG" => maximum(abs.(re.GG .- 1)), "pass" => e <= 1e-6)
    @printf("B(c) column: %d iterations, surface acc rel diff %.2e, max gamma %.2e\n", re.iterations, e, maximum(re.gamma_max))
end
out["peak_rss_gib"] = peak_rss_gib()
save("B_column", out)
