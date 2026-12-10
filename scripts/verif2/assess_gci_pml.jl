# Summarise gci4_*.json and pml_*.json into gci4.json (least-squares GCI + budget) and pml_rule.json.
include(joinpath(@__DIR__, "common.jl"))
include(joinpath(@__DIR__, "gci_fit.jl"))
rd(f) = (p = joinpath(OUT, f); isfile(p) ? JSON3.read(read(p, String), Dict{String,Any}) : nothing)
cv(d) = Dict(q => complex.(Float64.(v["re"]), Float64.(v["im"])) for (q, v) in d["curves"])
function chg(a, b)
    Dict(q => Dict("peak_change" => (maximum(abs, a[q]) - maximum(abs, b[q])) / maximum(abs, b[q]),
                   "curve_change" => maximum(abs, a[q] .- b[q]) / maximum(abs, b[q])) for q in keys(b))
end
"Peak of a 256-sample periodic curve after band-limited (Fourier) resampling on 8192 angles."
function finepeak(re, im)
    v = complex.(Float64.(re), Float64.(im)); n = length(v); ms = -n÷2+1:n÷2
    c = [sum(v[j] * cis(-m * 2pi * (j - 1) / n) for j in 1:n) / n for m in ms]
    th = range(0, 2pi; length=8193)[1:8192]
    maximum(abs(sum(c[i] * cis(m * t) for (i, m) in enumerate(ms))) for t in th)
end
maxabs(d, key) = maximum(abs(v[key]) for v in values(d))

# ---------------- PML ----------------
pml = Dict{String,Any}("rayleigh" => Dict{String,Any}(), "body" => Dict{String,Any}())
pr = rd("pml_rayleigh.json")
if pr !== nothing
    C = Dict(k => cv(v) for (k, v) in pr)
    for (tag, kD) in (("LR100_kD1e-05", 1e-5), ("LR100_kD0.001", 1e-3), ("LR10_kD1e-05", 1e-5)), cp in (30, 0)
        ref = "$(tag)_cp$(cp)_N40"; haskey(C, ref) || continue
        e = Dict{String,Any}("reference" => ref, "ndof" => Dict(n => pr["$(tag)_cp$(cp)_N$(n)"]["ndof"] for n in (10, 20, 40) if haskey(pr, "$(tag)_cp$(cp)_N$(n)")))
        for n in (10, 20)
            k = "$(tag)_cp$(cp)_N$(n)"; haskey(C, k) && (e["N$(n)_vs_N40"] = chg(C[k], C[ref]))
        end
        pml["rayleigh"]["$(tag)_cp$(cp)"] = e
    end
    for tag in ("LR100_kD1e-05", "LR100_kD0.001", "LR10_kD1e-05")
        a = "$(tag)_cp30_N40"; b = "$(tag)_cp0_N40"
        haskey(C, a) && haskey(C, b) && (pml["rayleigh"]["$(tag)_cp30_vs_cp0_at_N40"] = chg(C[a], C[b]))
    end
    for (k, b) in (("LR100_kD1e-05_cp30_N20_kfastP", "LR100_kD1e-05_cp30_N20"), ("LR10_kD1e-05_cp0_N20_kfastP", "LR10_kD1e-05_cp0_N20"),
                   ("LR100_kD1e-05_cp30_N20_dom2", "LR100_kD1e-05_cp30_N20"), ("LR10_kD1e-05_cp0_N20_dom2", "LR10_kD1e-05_cp0_N20"))
        haskey(C, k) && haskey(C, b) && (pml["rayleigh"]["$(k)_vs_base"] = chg(C[k], C[b]))
    end
    pml["rayleigh_peaks"] = Dict(k => v["peaks"] for (k, v) in pr)
end
pb = rd("pml_body.json")
if pb !== nothing
    C = Dict(k => cv(v) for (k, v) in pb)
    for fam in ("SV", "fastP"), f in (0.33, 3.3)
        tag = @sprintf("%s_f%g", fam, f); ref = "$(tag)_cp0_N40"; haskey(C, ref) || continue
        e = Dict{String,Any}("reference" => ref, "regime" => pb[ref]["regime"], "Lpml" => pb[ref]["Lpml"], "pml_beta" => pb[ref]["pml_beta"],
                             "Npml_generator" => pb[ref]["Npml_generator"])
        for k in keys(C)
            startswith(k, tag * "_") && k != ref && (e[replace(k, tag * "_" => "") * "_vs_cp0_N40"] = chg(C[k], C[ref]))
        end
        pml["body"][tag] = e
    end
    pml["body_peaks"] = Dict(k => v["peaks"] for (k, v) in pb)
end
save_json("pml_rule.json", pml)

# ---------------- GCI ----------------
gci = Dict{String,Any}("method" => "Eca & Hoekstra (2014) least squares, h_i = sqrt(ndof_finest/ndof_i); triplet orders for ratio-sqrt2 consecutive levels; Roache three-grid GCI on levels 1,2,3 for comparison",
                       "cases" => Dict{String,Any}())
for case in ("h2_kD1e-5", "h2_kD1e-3")
    d = rd("gci4_$(case).json"); d === nothing && continue
    cr = Dict{String,Any}()
    for seq in ("scaled", "pml40")
        ls = sort([v for (k, v) in d if startswith(k, seq * "_")], by=v -> v["level"])
        length(ls) >= 4 || continue
        lev = [v["level"] for v in ls]; nd = [v["ndof"] for v in ls]
        sr = Dict{String,Any}("levels" => lev, "ndof" => nd, "Nth" => [v["mesh"]["Nth"] for v in ls], "Npml" => [v["mesh"]["Npml"] for v in ls])
        for q in ("N", "M", "p", "dd")
            f256 = [v["peak"][q] for v in ls]
            f = [finepeak(v["curve_re"][q], v["curve_im"][q]) for v in ls]
            qq = Dict{String,Any}("peaks" => f, "peaks_256" => f256)
            # consecutive triplets (ratio sqrt2) and the 1-2-3 Roache sequence
            qq["triplet_orders"] = [(t = triplet(f[i], f[i+1], f[i+2], sqrt(2)); t.order) for i in 1:length(f)-2]
            i1, i2, i3 = findfirst(==(1.0), lev), findfirst(==(2.0), lev), findfirst(==(3.0), lev)
            if all(!isnothing, (i1, i2, i3))
                t = triplet(f[i1], f[i2], f[i3], 2.0)
                qq["roache_123"] = (; order=t.order, gci=t.order === nothing || t.order < 0.5 ? 3 * t.change_fine : 1.25 * t.change_fine / (2^t.order - 1), change_fine=t.change_fine)
            end
            # consecutive changes
            qq["changes"] = [abs(f[i+1] - f[i]) / abs(f[end]) for i in 1:length(f)-1]
            for (name, idx) in (("all$(length(f))", 1:length(f)), ("finest$(length(f) - 1)", 2:length(f)), ("finest4", max(1, length(f) - 3):length(f)), ("finest4_256", max(1, length(f) - 3):length(f)))
                src = name == "finest4_256" ? f256 : f
                ff = reverse(src[idx]); hh = reverse(sqrt.(nd[end] ./ nd[idx]))   # finest first
                u = ls_uncertainty(hh, ff)
                qq["ls_$(name)"] = Dict(pairs(u))
                # uncertainty of the level-3 value (production fine mesh): |phi_3 - phi_0| with the same safety factor, plus sigma
                i3 = findfirst(==(3.0), lev)
                if i3 !== nothing
                    qq["ls_$(name)"][:U_level3_rel] = (u.Fs * abs(src[i3] - u.extrapolated) + u.sigma) / abs(src[i3])
                end
            end
            sr[q] = qq
        end
        cr[seq] = sr
    end
    for k in keys(d)
        startswith(k, "freefield") && (cr[k] = d[k])
    end
    gci["cases"][case] = cr
end
save_json("gci4.json", gci)
for (case, cr) in gci["cases"], seq in ("scaled", "pml40")
    haskey(cr, seq) || continue
    for q in ("N", "M", "p", "dd")
        qq = cr[seq][q]
        @printf("%-10s %-6s %-2s peaks %s  orders %s  U4(3.5) %.3f%% p %.2f [%s]  U4(level3) %.3f%%  U4 on 256-sample peaks %.3f%%\n", case, seq, q,
                join([@sprintf("%.6g", x) for x in qq["peaks"]], " "), join([x === nothing ? "--" : @sprintf("%.2f", x) for x in qq["triplet_orders"]], " "),
                100qq["ls_finest4"][:U_rel], qq["ls_finest4"][:p_observed], qq["ls_finest4"][:fit_used], 100qq["ls_finest4"][:U_level3_rel], 100qq["ls_finest4_256"][:U_rel])
    end
end
