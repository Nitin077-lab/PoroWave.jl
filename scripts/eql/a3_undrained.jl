# Check A(a3) alone: FE frequency superposition in the undrained limit (k_D = 1e-8 m/s) vs the closed form.
# Darcy drag n^2 rho_f g / k_D = 1.2e11 kg m^-3 s^-1. EQL_RELATIVE=0 (absolute unknowns): the solve is accepted on
# finiteness. EQL_RELATIVE=1 (relative unknowns): a backward error of at most 1e-9 is enforced. Both runs record the
# measured backward errors next to the physical error.
include(joinpath(@__DIR__, "common.jl"))
include(joinpath(@__DIR__, "a_freefield_defs.jl"))
soil = production_material(kD=1e-8)
V = sqrt(soil.G / P.density(soil))
md = ff_model(soil)
spec = ricker_spectrum(NW); tt = (0:NW-1) .* spec.dt
nb = length(spec.f); Hfe = zeros(ComplexF64, nb, 3); bes = Float64[]
xy = [(md.mesh.X[1, k], md.mesh.X[2, k]) for k in md.pts]
t0 = time()
for k in bins(spec)
    w = 2pi * spec.f[k]; inc = vertical_body(soil, w; kind=:SV, hydraulic=IMPERMEABLE)
    A = P.assemble(md.meq, md.dm, md.emats, w; pml=P.fd_pml(md, w), ps=md.ps)
    f, _ = P.drm_force(md.meq, md.dm, md.emats, w, inc; ps=md.ps)
    d = Dict{String,Any}()
    rel = get(ENV, "EQL_RELATIVE", "0") == "1"
    x, _ = P.solve_constrained(A, f, md.T, md.g; backend=Symbol(get(ENV, "A3_BACKEND", "umfpack")), diagnostics=d, refine=3,
                               max_backward_error=rel ? 1e-9 : Inf, relative_pairs=rel ? P.relative_pairs(md.dm) : nothing)
    push!(bes, d["backward_error"])
    Hfe[k, :] .= P.fd_observe(md, x, inc)
end
yfe = P.synthesize(Hfe, spec)
ycf = [closed_form(t, p[2], V) for t in tt, p in xy]
e3 = [hist_err(yfe[:, j], ycf[:, j]) for j in 1:3]
@printf("A(a3) undrained FE vs closed form: e = %s; backward error max %.2e median %.2e (%.0f s)\n", string(round.(e3; sigdigits=3)), maximum(bes), sort(bes)[end ÷ 2], time() - t0)
save("A_a3_undrained" * get(ENV, "A3_TAG", ""), Dict("relative_unknowns" => get(ENV, "EQL_RELATIVE", "0") == "1", "backend" => get(ENV, "A3_BACKEND", "umfpack"), "kD" => 1e-8, "V" => V, "nodes" => xy, "a3_FE_vs_closed_form" => e3, "a3_pass" => all(<=(0.01), e3),
    "backward_error_max" => maximum(bes), "backward_error_median" => sort(bes)[end ÷ 2], "acceptance" => get(ENV, "EQL_RELATIVE", "0") == "1" ? "backward error <= 1e-9" : "finiteness only",
    "seconds" => time() - t0, "peak_rss_gib" => peak_rss_gib()))
