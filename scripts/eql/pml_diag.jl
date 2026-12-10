# Revision R1 (Dec 2026): diagnosis of the absorbing layers of the earthquake model, frequency by frequency.
# Standard undrained and drained tunnel models with the column properties held fixed (as compare_practice.jl std), for
# the level, box and absorbing layers of the environment (CMP_LEVEL, CMP_BOX, CMP_PML). For every frequency of PD_FREQS:
#   - the stretch coefficient of the absorbing layer (beta) and its largest modulus;
#   - the peaks over the liner of |M|, |N| and |p| per unit outcrop displacement (complex transfer functions);
#   - the componentwise backward error and the estimated forward errors (U, W, p, W - U) of the absolute factorization;
#   - the same system solved with the relative unknowns w = W - U (another elimination): the largest difference of the
#     liner moments between the two solutions, relative to the peak moment (a direct measure of the solution error).
# PD_UMF=1 adds a third solve with UMFPACK. Output PD_L<level><tags>.json.
include(joinpath(@__DIR__, "common.jl"))
include(joinpath(@__DIR__, "levels.jl"))
const NFFT = 4096; const MW = 6.9; const RG = P.strain_ratio(MW)
const LEVEL = parse(Int, get(ENV, "CMP_LEVEL", "0"))
const FREQS = parse.(Float64, split(get(ENV, "PD_FREQS", "0.05,0.1,0.2,0.3,0.5,0.75,1.0,1.5,2.0,3.0,4.0,6.0,8.0"), ","))
const UMF = get(ENV, "PD_UMF", "0") == "1"
const FAST = get(ENV, "PD_FAST", "0") == "1"     # one solve per frequency (no relative factorization, no forward estimate)
P.PML_NQ[] = parse(Int, get(ENV, "PD_PML_NQ", "3"))     # Gauss order in the absorbing-layer elements (study)
# trial designs of the stretch: PD_BETA_SCALE multiplies the imaginary stretch coefficient; PD_BETA_MAX caps it;
# PD_BETA_RE sets a real stretch coefficient (default: the production design, scale 1, no cap, real part 0)
const BSCALE = parse(Float64, get(ENV, "PD_BETA_SCALE", "1")); const BMAX = parse(Float64, get(ENV, "PD_BETA_MAX", "Inf"))
const BRE = parse(Float64, get(ENV, "PD_BETA_RE", "0"))
# PD_MPML = p: multiaxial ratio of the PML (default: the solver default P.FD_PML_RATIO; 0 = classical PML)
const MPML_DEFAULT = 0.02    # the solver default of FD_PML_RATIO (common.jl may already have applied EQL_PML_RATIO)
haskey(ENV, "PD_MPML") && (P.FD_PML_RATIO[] = parse(Float64, ENV["PD_MPML"]))
const MPML = P.FD_PML_RATIO[]
trial_pml(p0) = P.PML(p0.x0, p0.y0, p0.Lx, p0.Ly, complex(real(p0.beta) + BRE, min(BSCALE * imag(p0.beta), BMAX)), p0.m, p0.ytop, p0.ratio)
rec = elcentro()
spec0 = P.record_spectrum(rec.acc, rec.dt; N=NFFT)
pga_proc = maximum(abs, processed_record(rec.acc, rec.dt; N=NFFT))
sp = P.RecordSpectrum(spec0.dt, spec0.N, spec0.nt, spec0.f, spec0.X .* (0.1 * 9.80665 / pga_proc))
pressure_free_sand(kD) = (s = eql_sand(kD=kD); Biot(s.G, s.nu, s.n, s.rho_s, s.rho_f, s.alpha, Inf, kD, s.g, s.tau, s.inertia))
hyd = Dict(:wall => IMPERMEABLE, :surface => IMPERMEABLE)
ts = eql_sand(kD=1e-8)
liner = reference_liner(eql_sand(kD=1e-4))
mk(soil) = P.fd_model(; soil, liner, meshkw=level_kw(LEVEL; yrows=load_rows(LEVEL)), hydraulics=hyd)
mdu = mk(eql_sand(kD=1e-7))
yl = P.mesh_ylines(mdu); nl = length(yl) - 1
c = P.column_eql(ts, yl, [DarendeliCurves(; sigma_m=P.geostatic_mean_stress(ts, -(yl[i] + yl[i+1]) / 2)) for i in 1:nl], sp;
                 input=:acceleration, control=:outcrop, Rgamma=RG, tol=0.02, maxit=20, taper=eq_taper)
c.converged || error("column did not converge")
out = Dict{String,Any}("level" => LEVEL, "box" => get(ENV, "CMP_BOX", ""), "pml" => get(ENV, "CMP_PML", ""), "freqs" => FREQS,
                       "Lpml" => mdu.mesh.info[:Lpml], "Npml" => mdu.mesh.info[:Npml], "dofs" => size(mdu.T, 2))
relM(a, b, lay) = maximum(abs.(a[lay.M] .- b[lay.M])) / maximum(abs, a[lay.M])
for (lab, soil) in (("undrained", eql_sand(kD=1e-7)), ("drained", pressure_free_sand(1e-5)))
    md0 = lab == "undrained" ? mdu : mk(soil)
    col = BiotColumn(yl, 1, Any[EQBiot(soil, c.GG[i] * soil.G, c.xi[i]) for i in 1:nl], soil)
    md = P.set_layered(md0, col)
    lay = P.obs_layout(md, zeros(ComplexF64, md.dm.n))
    cert = (; classes=P.dof_classes(md.dm), pairs=P.relative_pairs(md.dm))
    rows = Any[]
    for f in FREQS
        w = 2pi * f; inc = P.ColumnField(P.column_solve(col, w; control=:outcrop))
        pml = trial_pml(P.fd_pml(md, w))
        A = P.assemble(md.meq, md.dm, md.emats, w; pml, ps=md.ps)
        fr, _ = P.drm_force(md.meq, md.dm, md.emats, w, inc; ps=md.ps)
        d1 = Dict{String,Any}(); d2 = Dict{String,Any}()
        t0 = time()
        x1, _ = P.solve_constrained(A, fr, md.T, md.g; backend=P.FD_BACKEND[], matrix_symmetry=:symmetric, max_backward_error=Inf,
                                    diagnostics=d1, certify=FAST ? nothing : cert, refine=1)
        x2 = FAST ? x1 : P.solve_constrained(A, fr, md.T, md.g; backend=P.FD_BACKEND[], matrix_symmetry=:symmetric, max_backward_error=Inf,
                                    diagnostics=d2, certify=cert, refine=1, relative_pairs=cert.pairs)[1]
        FAST && (merge!(d2, d1); d1["forward_error"] = d2["forward_error"] = Dict("U" => NaN, "W-U" => NaN))
        o1 = P.fd_observe(md, x1, inc); o2 = P.fd_observe(md, x2, inc)
        bb = pml.beta
        r = Dict{String,Any}("f" => f, "beta_re" => real(bb), "beta_im" => imag(bb),
                             "M" => maximum(abs, o1[lay.M]), "N" => maximum(abs, o1[lay.N]), "p" => isempty(lay.p) ? 0.0 : maximum(abs, o1[lay.p]),
                             "M_rel" => maximum(abs, o2[lay.M]), "N_rel" => maximum(abs, o2[lay.N]),
                             "backward_abs" => d1["backward_error"], "backward_rel" => d2["backward_error"],
                             "forward_abs" => d1["forward_error"], "forward_rel" => d2["forward_error"],
                             "dM_abs_vs_rel" => relM(o1, o2, lay), "dx_abs_vs_rel" => norm(x1 .- x2) / norm(x1))
        if UMF
            d3 = Dict{String,Any}()
            x3, _ = P.solve_constrained(A, fr, md.T, md.g; backend=:umfpack, matrix_symmetry=:symmetric, max_backward_error=Inf, diagnostics=d3, refine=1)
            o3 = P.fd_observe(md, x3, inc)
            r["M_umf"] = maximum(abs, o3[lay.M]); r["dM_abs_vs_umf"] = relM(o1, o3, lay); r["backward_umf"] = d3["backward_error"]
        end
        push!(rows, r)
        @printf("%-9s f %5.2f Hz |beta| %8.1f: M %.4e (rel %.4e%s) N %.4e | berr %.1e/%.1e | ferr U %.1e/%.1e W-U %.1e/%.1e | dM abs-rel %.2e%s (%.0f s)\n",
                lab, f, abs(bb), r["M"], r["M_rel"], UMF ? @sprintf(", umf %.4e", r["M_umf"]) : "", r["N"], r["backward_abs"], r["backward_rel"],
                d1["forward_error"]["U"], d2["forward_error"]["U"], d1["forward_error"]["W-U"], d2["forward_error"]["W-U"], r["dM_abs_vs_rel"],
                UMF ? @sprintf(", abs-umf %.2e", r["dM_abs_vs_umf"]) : "", time() - t0); flush(stdout)
    end
    out[lab] = rows
end
tag = (isempty(get(ENV, "CMP_BOX", "")) ? "" : "_box_" * replace(ENV["CMP_BOX"], ":" => "_")) *
      (isempty(get(ENV, "CMP_PML", "")) ? "" : "_pml_" * replace(replace(ENV["CMP_PML"], ":" => "_"), "." => "p")) *
      (BSCALE == 1 ? "" : "_bs" * replace(string(BSCALE), "." => "p")) * (isfinite(BMAX) ? "_bmax" * replace(string(BMAX), "." => "p") : "") *
      (BRE == 0 ? "" : "_bre" * replace(string(BRE), "." => "p")) * (P.PML_NQ[] == 3 ? "" : "_nq$(P.PML_NQ[])") *
      (MPML == MPML_DEFAULT ? "" : "_mpml" * replace(string(MPML), "." => "p"))
out["pml_ratio"] = MPML; out["beta_scale"] = BSCALE; out["beta_max"] = isfinite(BMAX) ? BMAX : -1.0; out["beta_re"] = BRE
save("PD_L$(LEVEL)" * tag, out)
