# Revision R1 (Dec 2026), reviewer 1 point 2: export of the total-stress EQL column of the comparison with standard
# practice (rows of the 32 x 16 m box, level 0; El Centro NS processed and scaled to 0.1 g and 0.4 g, outcrop at the
# base of the 20 m column) for the comparison with an established site-response program (python/pystrata_compare.py).
# Writes column_export.json: rows, unit weight, Vs, sigma'_m per layer, processed outcrop motion, and the PoroWave
# result (G/Gmax, damping, peak strain, surface acceleration history) per PGA.
include(joinpath(@__DIR__, "common.jl"))
include(joinpath(@__DIR__, "levels.jl"))
const NFFT = 4096; const MW = 6.9; const RG = P.strain_ratio(MW)
rec = elcentro()
spec0 = P.record_spectrum(rec.acc, rec.dt; N=NFFT)
proc = processed_record(rec.acc, rec.dt; N=NFFT)
pga_proc = maximum(abs, proc)
# revision R1 (audit): the complete processed input of the frequency-domain analysis (all NFFT samples, including the
# tail of the zero-phase filter), so that both programs receive the same motion; and a tight convergence tolerance of
# the column (EQL_COL_TOL, relative; default 0.001 = 0.1 %) so that stopping rules do not enter the comparison
procfull = let sp = P.record_spectrum(rec.acc, rec.dt; N=NFFT); P.inverse_real([sp.X[k] * eq_taper(sp.f[k]) for k in eachindex(sp.f)], NFFT) end
const COLTOL = parse(Float64, get(ENV, "EQL_COL_TOL", "0.001"))
scaled(target_g) = P.RecordSpectrum(spec0.dt, spec0.N, spec0.nt, spec0.f, spec0.X .* (target_g * 9.80665 / pga_proc))
ts = eql_sand(kD=1e-8)
md = P.fd_model(; soil=eql_sand(kD=1e-7), liner=reference_liner(ts), meshkw=level_kw(0; yrows=load_rows(0)),
                hydraulics=Dict(:wall => IMPERMEABLE, :surface => IMPERMEABLE))
yl = P.mesh_ylines(md); nl = length(yl) - 1
zmid = [-(yl[i] + yl[i+1]) / 2 for i in 1:nl]
sig = [P.geostatic_mean_stress(ts, z) for z in zmid]
curves = [DarendeliCurves(; sigma_m=s) for s in sig]
rho = P.density(ts)
out = Dict{String,Any}("ylines" => yl, "z_mid" => zmid, "sigma_m_Pa" => sig, "rho_sat" => rho, "G0" => ts.G,
                       "Vs" => sqrt(ts.G / rho), "Rgamma" => RG, "dt" => rec.dt, "nfft" => NFFT, "record_sha256" => rec.sha256,
                       "taper" => Dict("hp" => collect(EQ_TAPER.hp), "lp" => collect(EQ_TAPER.lp)),
                       "darendeli" => Dict("PI" => 0.0, "OCR" => 1.0, "freq" => 1.0, "N" => 10.0, "K0" => 0.5),
                       "curves_GG_at_1e-4" => [P.modulus_ratio(c, 1e-4) for c in curves],
                       "curves_xi_at_1e-4" => [P.damping_ratio(c, 1e-4) for c in curves])
for target in (0.1, 0.4)
    sp = scaled(target)
    r = P.column_eql(ts, yl, curves, sp; input=:acceleration, control=:outcrop, Rgamma=RG, tol=COLTOL, maxit=100, taper=eq_taper)
    r.converged || error("column did not converge to $(COLTOL)")
    s = target * 9.80665 / pga_proc
    out["$(target)g"] = Dict("outcrop_acc" => procfull .* s, "tol_relative" => COLTOL,
                             "last_change_GG" => r.history[end].max_dG, "last_change_xi" => r.history[end].max_dxi, "GG" => r.GG, "xi" => r.xi, "gamma_max" => r.gamma_max,
                             "surface_acc" => r.surface_acc, "iterations" => r.iterations, "converged" => r.converged,
                             "pga_surface_g" => maximum(abs, r.surface_acc) / 9.80665)
    @printf("%.1f g: %d iterations, surface PGA %.4f g, min G/Gmax %.3f, max xi %.4f, max gamma %.3e\n", target, r.iterations,
            maximum(abs, r.surface_acc) / 9.80665, minimum(r.GG), maximum(r.xi), maximum(r.gamma_max))
end
save("column_export", out)
