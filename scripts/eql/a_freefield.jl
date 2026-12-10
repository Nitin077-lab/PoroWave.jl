include(joinpath(@__DIR__, "common.jl"))
include(joinpath(@__DIR__, "a_freefield_defs.jl"))
out = Dict{String,Any}("protocol" => "A(a), A(c) free field", "fc" => FC, "t0" => T0, "window" => TW, "N" => NW, "fmax" => FMAX)
spec = ricker_spectrum(NW)
tt = (0:NW-1) .* spec.dt
for kD in (1e-5, 1e-3)
    soil = production_material(kD=kD)
    md = ff_model(soil)
    Hfe, Han, xy, secs = ff_tf(md, soil, spec)
    yfe = P.synthesize(Hfe, spec); yan = P.synthesize(Han, spec)
    e = [hist_err(yfe[:, j], yan[:, j]) for j in 1:3]
    Vs = sqrt(soil.G / P.density(soil))
    c = causality(yfe, spec, xy, Vs)
    r = Dict("kD" => kD, "points" => xy, "a1_FE_vs_analytic" => e, "a1_pass" => all(<=(0.01), e),
             "c1_precursor_FE" => c, "c1_precursor_analytic" => causality(yan, spec, xy, Vs), "c1_pass" => all(<=(1e-3), c),
             "solve_seconds" => secs, "nbins" => length(bins(spec)), "dofs" => size(md.T, 2), "elements" => size(md.mesh.E, 2),
             "peak_surface" => maximum(abs, yfe[:, 1]))
    @printf("kD=%g: A(a1) e = %s  causality %s  (%.0f s, %d dofs)\n", kD, string(round.(e; sigdigits=3)), string(round.(c; sigdigits=2)), secs, size(md.T, 2))
    if kD == 1e-5
        # A(c2): doubled window
        spec2 = ricker_spectrum(2NW)
        Hfe2, _, _, s2 = ff_tf(md, soil, spec2)
        y2 = P.synthesize(Hfe2, spec2)
        e2 = [maximum(abs.(y2[1:NW, j] .- yfe[:, j])) / maximum(abs.(yfe[:, j])) for j in 1:3]
        r["c2_window_doubling"] = e2; r["c2_pass"] = all(<=(1e-3), e2)
        @printf("  A(c2) window doubling change %s\n", string(round.(e2; sigdigits=3)))
        save_csv("a_freefield_kD1e-5_histories", ["t", "fe_surface", "an_surface", "fe_y-4", "an_y-4", "fe_y-8", "an_y-8"],
                 [collect(tt), yfe[:, 1], yan[:, 1], yfe[:, 2], yan[:, 2], yfe[:, 3], yan[:, 3]])
    end
    out["kD=$kD"] = r
end
# A(a2), A(a3): elastic limits vs closed form
for (lab, kD) in (("undrained", 1e-8), ("drained_nodrag", Inf))
    soil = production_material(kD=kD)
    V = lab == "undrained" ? sqrt(soil.G / P.density(soil)) : sqrt(soil.G / ((1 - soil.n) * soil.rho_s))
    xy = PTS
    nb = length(spec.f); Han = zeros(ComplexF64, nb, 3)
    for k in bins(spec)
        inc = vertical_body(soil, 2pi * spec.f[k]; kind=:SV, hydraulic=IMPERMEABLE)
        Han[k, :] .= [P.field(inc, p...).U[1] for p in xy]
    end
    yan = P.synthesize(Han, spec)
    ycf = [closed_form(t, p[2], V) for t in tt, p in xy]
    e2 = [hist_err(yan[:, j], ycf[:, j]) for j in 1:3]
    r = Dict("kD" => kD, "V" => V, "a2_analytic_vs_closed_form" => e2, "a2_pass" => all(<=(0.01), e2))
    @printf("%s: A(a2) e = %s\n", lab, string(round.(e2; sigdigits=3)))
    out[lab] = r
end
out["peak_rss_gib"] = peak_rss_gib()
save("A_a_freefield", out)
