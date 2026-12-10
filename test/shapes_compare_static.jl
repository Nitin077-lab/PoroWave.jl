# Shapes S2b verdict: PoroWave static path (finest level) against the independent P2 code (P2+bubble with discontinuous P1 pressure in the undrained limit; finest mesh).
# Protocol addendum 4: PoroWave default observer (Barlow-point recovery `Nr`, `Mr`, recovered wall hoop `hoop_r`) against
# the patch-recovered (SPR) quantities of the independent code (`N_spr`, `M_spr`, `hoop_spr`); the direct PoroWave
# sections and the pointwise independent values are reported as diagnostics.
include(joinpath(@__DIR__, "shapes_common.jl"))

function compare_static()
    pw = joinpath(RESULTS, "static"); ind = joinpath(RESULTS, "indep"); verdict = Dict{String,Any}(); allpass = true
    for tag in ("hs", "rr05"), limit in ("drained", "ideal_undrained"), load in ("shear", "uniaxial")
        a = JSON3.read(read(joinpath(pw, "indep_$(tag)_$(limit)_$(load)_2.5.json"), String))
        lv = [l for l in 0:5 if isfile(joinpath(ind, "$(tag)_$(limit)_$(load)_h$(l).json"))]
        b = [JSON3.read(read(joinpath(ind, "$(tag)_$(limit)_$(load)_h$(l).json"), String)) for l in lv]
        r = b[end]; rs = [q.s for q in r.rows]
        idx = [argmin(abs.(rs .- s)) for s in a.s]
        maximum(abs.(rs[idx] .- a.s)) < 1e-9 || error("Station sets differ")
        geo = maximum(hypot(a.x_mid[i] - r.rows[idx[i]].x, a.y_mid[i] - r.rows[idx[i]].y) for i in eachindex(idx))
        rel(q, ref) = maximum(abs.(q .- ref)) / maximum(abs, ref)
        out = Dict{String,Any}("station_geometry_mismatch" => geo, "ind_levels" => lv)
        for (k, kpw, kind) in (("N", :Nr, :N_spr), ("M", :Mr, :M_spr), ("hoop", :hoop_r, :hoop_spr),
                               ("N_direct", :N, :N), ("M_direct", :M, :M), ("hoop_direct", :hoop, :hoop))
            ref = [r.rows[i][kind] for i in idx]
            out[k * "_diff_over_peak"] = rel(collect(a[kpw]), ref)
            out[k * "_peak_PW"] = maximum(abs, a[kpw]); out[k * "_peak_ind"] = maximum(abs, ref)
            # independent self-convergence (two finest meshes) on the same stations, and the full sequence
            out[k * "_ind_self_change"] = rel(ref, [b[end-1].rows[i][kind] for i in idx])
            out[k * "_ind_changes"] = [rel([b[j+1].rows[i][kind] for i in idx], [b[j].rows[i][kind] for i in idx]) for j in 1:length(b)-1]
            out[k * "_ind_peaks"] = [maximum(abs, [q.rows[i][kind] for i in idx]) for q in b]
            # PoroWave against each independent mesh
            out[k * "_diff_by_ind_level"] = [rel(collect(a[kpw]), [q.rows[i][kind] for i in idx]) for q in b]
        end
        # diagnostic only (not the criterion): the same measures without the stations within 0.05 m of a curvature jump
        L = a.perimeter; far = [all(abs(mod(s - j + L / 2, L) - L / 2) > 0.05 for j in a.joins) for s in a.s]
        for (k, kpw, kind) in (("N", :Nr, :N_spr), ("M", :Mr, :M_spr), ("hoop", :hoop_r, :hoop_spr))
            ref = [r.rows[i][kind] for i in idx]; pk = maximum(abs, ref)
            out[k * "_diff_over_peak_away_from_joins"] = maximum(abs.(collect(a[kpw])[far] .- ref[far])) / pk
            out[k * "_ind_self_change_away_from_joins"] = maximum(abs.(ref[far] .- [b[end-1].rows[i][kind] for i in idx][far])) / pk
        end
        dref = [q.delta_d for q in r.chords]; out["delta_d_diff_over_peak"] = rel(collect(a.delta_d), dref)
        out["delta_d_ind_self_change"] = rel(dref, [q.delta_d for q in b[end-1].chords])
        out["delta_d_peak_PW"] = maximum(abs, a.delta_d)
        out["ind_meshes"] = [(; nodes=q.nodes, triangles=q.triangles_soil + q.triangles_liner, dofs=q.dofs, elapsed_s=q.elapsed_s) for q in b]
        out["PW_elements"] = a.elements
        ks = ("N", "M", "hoop")
        out["reference_sufficient"] = all(out[k * "_ind_self_change"] <= 3e-3 for k in ks) && out["delta_d_ind_self_change"] <= 3e-3
        out["reference_self_change_le_0.1pct"] = Dict(k => out[k * "_ind_self_change"] <= 1e-3 for k in ks)
        out["quantity_pass"] = Dict(k => out[k * "_diff_over_peak"] <= 1e-2 && out[k * "_ind_self_change"] <= 3e-3 for k in ks)
        out["quantity_pass"]["delta_d"] = out["delta_d_diff_over_peak"] <= 1e-2 && out["delta_d_ind_self_change"] <= 3e-3
        out["pass"] = all(values(out["quantity_pass"])); allpass &= out["pass"]
        verdict["$(tag)_$(limit)_$(load)"] = out
        println(tag, " ", limit, " ", load, ": ", Dict(k => round(100v; sigdigits=3) for (k, v) in out if v isa Real && !(v isa Bool) && (endswith(k, "over_peak") || endswith(k, "self_change"))),
            " pass=", out["pass"]); flush(stdout)
    end
    verdict["pass"] = allpass
    save_result("S2b_independent_verdict", verdict)
end
compare_static()
