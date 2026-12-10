# Protocol A(3): El Centro 1940 NS as free-field surface motion; shallow lined tunnel (H/R = 2), reference soil,
# k_D = 1e-5 and 1e-3 m/s. Coarse frequency grid with cubic-spline interpolation (check against the halved step),
# PML/domain check at four frequencies.
include(joinpath(@__DIR__, "common.jl"))
const NFFT = 4096
step = isempty(ARGS) ? "all" : ARGS[1]

rec = elcentro()
spec = P.record_spectrum(rec.acc, rec.dt; N=NFFT)
accp = processed_record(rec.acc, rec.dt; N=NFFT)
fc = collect(0.05:0.05:8.0)
fmid = collect(0.075:0.05:7.975)
level0(; Lx=16.0, Ly=20.0, Lpml=16.0, Npml=16) =
    P.eq_mesh_kwargs(R=R0, H=H0, tl=TL, Nth=64, Nl=4, hmax=1.0, dr_wall=R0 / 50, Lx=Lx, Ly=Ly, Lpml=Lpml, Npml=Npml)

function peaks_of(H, lay, fgrid; spec=spec)
    Hb = P.interpolate_tf(fgrid, H, spec)
    Y = P.synthesize(Hb, spec; input=:acceleration, taper=eq_taper)
    t = (0:spec.N-1) .* spec.dt
    res = Dict{String,Any}()
    for (q, r) in (("N", lay.N), ("M", lay.M), ("p", lay.p))
        A = Y[:, r]; i = argmax(abs.(A)); it, jt = Tuple(CartesianIndices(A)[i])
        res[q] = Dict("peak" => abs(A[i]), "signed" => A[i], "time" => t[it],
                      "theta" => q == "p" ? lay.theta_wall[jt] : lay.theta[jt])
    end
    # free-field check: surface node at x = 0 reproduces the input acceleration
    Ys = P.synthesize(Hb[:, lay.surf], spec; input=:acceleration, derivative=2, taper=eq_taper)
    res["surface_acc_peaks"] = vec(maximum(abs, Ys; dims=1))
    res, Y
end

out = Dict{String,Any}("protocol" => "A(3) El Centro demonstration", "record" => Dict("source" => "vibrationdata.com/elcentro_NS.dat (PEER; CIT-SMARTS corrected)",
    "sha256" => rec.sha256, "dt" => rec.dt, "samples" => length(rec.acc), "pga_raw_g" => maximum(abs, rec.acc) / 9.80665,
    "pga_processed_g" => maximum(abs, accp) / 9.80665), "N" => NFFT, "taper" => EQ_TAPER, "coarse_df" => 0.05)
@printf("El Centro NS: %d samples, PGA raw %.3f g, processed %.3f g\n", length(rec.acc), maximum(abs, rec.acc) / 9.80665, maximum(abs, accp) / 9.80665)

for kD in (1e-5, 1e-3)
    soil = production_material(kD=kD)
    t0 = time()
    md = P.fd_model(; soil, liner=reference_liner(soil), meshkw=level0(), surface_x=[0.0, 4.0, 7.6, 12.0])
    lay = P.obs_layout(md, zeros(ComplexF64, md.dm.n))
    inc(w) = P.sv_surface_control(soil, w)
    H = P.fd_transfer(md, fc, inc; verbose=true)
    secs = time() - t0
    res, Y = peaks_of(H, lay, fc)
    r = Dict{String,Any}("kD" => kD, "peaks" => res, "seconds" => secs, "elements" => size(md.mesh.E, 2), "dofs" => size(md.T, 2),
                         "peak_rss_gib" => peak_rss_gib())
    @printf("kD = %g: peak N %.4g N/m, M %.4g N m/m, p %.4g Pa (%.0f s, %d dofs)\n", kD, res["N"]["peak"], res["M"]["peak"], res["p"]["peak"], secs, size(md.T, 2))
    t = (0:NFFT-1) .* spec.dt
    jN = findfirst(==(res["N"]["theta"]), lay.theta); jM = findfirst(==(res["M"]["theta"]), lay.theta); jp = findfirst(==(res["p"]["theta"]), lay.theta_wall)
    save_csv("A3_elcentro_kD$(kD)_histories", ["t", "acc_input", "N", "M", "p"],
             [collect(t), vcat(accp, zeros(NFFT - length(accp))), Y[:, lay.N[jN]], Y[:, lay.M[jM]], Y[:, lay.p[jp]]])
    save_csv("A3_elcentro_kD$(kD)_tf", vcat(["f"], ["reN_$i" for i in (jN,)], ["imN_$i" for i in (jN,)], ["reM", "imM", "rep", "imp"]),
             [fc, real.(H[:, lay.N[jN]]), imag.(H[:, lay.N[jN]]), real.(H[:, lay.M[jM]]), imag.(H[:, lay.M[jM]]), real.(H[:, lay.p[jp]]), imag.(H[:, lay.p[jp]])])
    if kD == 1e-5
        # interpolation check: halved step
        Hm = P.fd_transfer(md, fmid, inc; verbose=true)
        ff = sort(vcat(fc, fmid)); perm = sortperm(vcat(fc, fmid)); Hf = vcat(H, Hm)[perm, :]
        res2, Y2 = peaks_of(Hf, lay, ff)
        r["interp_check"] = Dict(q => abs(res2[q]["peak"] - res[q]["peak"]) / res2[q]["peak"] for q in ("N", "M", "p"))
        r["interp_check_hist"] = Dict(q => maximum(abs.(Y2[:, rr] .- Y[:, rr])) / maximum(abs, Y2[:, rr]) for (q, rr) in (("N", lay.N), ("M", lay.M), ("p", lay.p)))
        r["interp_pass"] = all(<=(0.01), values(r["interp_check"]))
        r["peaks_fine"] = res2
        @printf("  interpolation check (df 0.05 vs 0.025): peaks %s, histories %s\n", string(r["interp_check"]), string(r["interp_check_hist"]))
        # PML / domain check
        md2 = P.fd_model(; soil, liner=reference_liner(soil), meshkw=level0(Lx=32.0, Ly=40.0, Lpml=32.0, Npml=32))
        pc = Dict{String,Any}()
        for f in (0.1, 0.5, 2.0, 8.0)
            w = 2pi * f; i1 = inc(w)
            a = P.fd_observe(md, P.fd_solve(md, w, i1), i1); b = P.fd_observe(md2, P.fd_solve(md2, w, i1), i1)
            pc[string(f)] = Dict(q => maximum(abs.(a[rr] .- b[rr])) / maximum(abs, b[rr]) for (q, rr) in (("N", lay.N), ("M", lay.M), ("p", lay.p)))
            @printf("  PML/domain doubling at %.2f Hz: %s\n", f, string(pc[string(f)]))
        end
        r["pml_domain_check"] = pc; r["doubled_dofs"] = size(md2.T, 2)
    end
    out["kD=$kD"] = r
end
out["peak_rss_gib"] = peak_rss_gib()
save("A3_elcentro", out)
