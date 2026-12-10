# Protocol A(b), A(c): lined tunnel under a Ricker SV pulse; frequency superposition vs HHT time integration on the
# same mesh (graded viscous absorbing layer instead of the PML; same K, C, M and DRM operators in both methods).
include(joinpath(@__DIR__, "common.jl"))

const FC = 1.5; const T0 = 1.5; const TW = 20.48; const FMAX = 6.0

soil = production_material(kD=1e-5)
liner = reference_liner(soil)
kw = P.eq_mesh_kwargs(R=R0, H=H0, tl=TL, Nth=64, Nl=4, hmax=1.0, dr_wall=R0 / 50, Npml=16)
t_setup = time()
md = P.fd_model(; soil, liner, meshkw=kw)
mda = P.biot_absorbing(md; a0max=3 * 2pi * FC)
K, C, M = P.assemble_KCM(mda.meq, mda.dm, mda.emats; ps=md.ps)
BK, BC, BM = P.drm_operators(mda.meq, mda.dm, mda.emats; ps=md.ps)
T = md.T; Tt = sparse(transpose(T))
ld = sort!(unique(vcat(findnz(BK)[2], findnz(BC)[2], findnz(BM)[2])))
lnodes = unique(vec(md.mesh.E[:, md.mesh.region .== :layer]))
rec = P.wall_record_dofs(md)
x0 = zeros(ComplexF64, md.dm.n); lay = P.obs_layout(md, x0)
@printf("model: %d elements, %d reduced dofs, %d layer dofs, %d recorded dofs, setup %.1f s\n", size(md.mesh.E, 2), size(T, 2), length(ld), length(rec), time() - t_setup)
out = Dict{String,Any}("protocol" => "A(b), A(c) lined tunnel FS vs HHT", "elements" => size(md.mesh.E, 2), "dofs" => size(T, 2),
                       "a0max" => 3 * 2pi * FC, "fc" => FC, "t0" => T0, "window" => TW)

# DRM operators vs drm_force at one frequency (consistency of the split K, C, M operators)
let w = 2pi * 1.7, inc = vertical_body(soil, w; kind=:SV, hydraulic=IMPERMEABLE)
    u0 = zeros(ComplexF64, md.dm.n); P.nodal_incident!(u0, md.mesh, md.dm, lnodes, inc; ps=md.ps)
    f1 = (BK .- (im * w) .* BC .- w^2 .* BM) * u0
    f0, _ = P.drm_force(mda.meq, mda.dm, mda.emats, w, inc; ps=md.ps)
    out["drm_operator_consistency"] = norm(f1 .- f0) / norm(f0)
    @printf("DRM operator consistency %.2e\n", out["drm_operator_consistency"])
end

"Frequency superposition data on the window TW: observation TFs and incident layer TFs (rows: bins 0..N/2)."
function fs_tfs(N)
    spec_f = collect(0:N÷2) ./ TW
    kb = [k for k in 2:length(spec_f) if spec_f[k] <= FMAX + 1e-12]
    Hobs = zeros(ComplexF64, length(spec_f), lay.p[end]); Hinc = zeros(ComplexF64, length(spec_f), length(ld))
    t0 = time()
    for k in kb
        w = 2pi * spec_f[k]
        inc = vertical_body(soil, w; kind=:SV, hydraulic=IMPERMEABLE)
        u0 = zeros(ComplexF64, md.dm.n); P.nodal_incident!(u0, md.mesh, md.dm, lnodes, inc; ps=md.ps)
        S = K .- (im * w) .* C .- w^2 .* M
        F = (BK .- (im * w) .* BC .- w^2 .* BM) * u0
        x = T * (lu(Tt * S * T) \ (Tt * F))
        Hobs[k, :] .= P.fd_observe(md, x, inc)
        Hinc[k, :] .= u0[ld]
    end
    Hobs, Hinc, time() - t0, length(kb)
end

Hobs, Hinc, fs_secs, nb = fs_tfs(4096)
out["fs_seconds"] = fs_secs; out["fs_bins"] = nb
@printf("FS: %d bins, %.0f s\n", nb, fs_secs)
pad_rows(H, N) = vcat(H, zeros(ComplexF64, N ÷ 2 + 1 - size(H, 1), size(H, 2)))
rick(N) = (dt = TW / N; P.record_spectrum(ricker.((0:N-1) .* dt, FC, T0), dt; N))
spec0 = rick(4096)
Yfs = P.synthesize(Hobs, spec0)       # 4096 x nobs
qty = Dict("N" => lay.N, "M" => lay.M, "p" => lay.p)
peakfs = Dict(q => maximum(abs, Yfs[:, r]) for (q, r) in qty)
out["peak_fs"] = peakfs
# A(c1): precursor before arrival at the DRM box bottom
Vs = sqrt(soil.G / P.density(soil)); ta = T0 - 1.2 / FC - md.mesh.info[:d] / Vs
idx = findall(<(ta), (0:4095) .* spec0.dt)
out["c1_arrival_time"] = ta
out["c1_precursor"] = Dict(q => maximum(abs, Yfs[idx, r]) / peakfs[q] for (q, r) in qty)
@printf("A(c1) precursor (t < %.3f s): %s\n", ta, string(out["c1_precursor"]))

errs = Dict{String,Any}()
for (N, stride) in ((4096, 1), (8192, 2), (16384, 4))
    dt = TW / N
    sp = rick(N)
    U0 = P.synthesize(pad_rows(Hinc, N), sp); V0 = P.synthesize(pad_rows(Hinc, N), sp; derivative=1); A0 = P.synthesize(pad_rows(Hinc, N), sp; derivative=2)
    Gk = Tt * BK[:, ld]; Gc = Tt * BC[:, ld]; Gm = Tt * BM[:, ld]
    force(s) = Gk * view(U0, s + 1, :) .+ Gc * view(V0, s + 1, :) .+ Gm * view(A0, s + 1, :)
    t0 = time()
    Hrec = P.integrate_hht_load(K, C, M, T, force; dt, nsteps=N - 1, alpha=0.0, record=rec)
    secs = time() - t0
    Ytd = zeros(4096, size(Yfs, 2))
    xs = zeros(ComplexF64, md.dm.n)
    for (i, s) in enumerate(1:stride:N)
        xs[rec] .= Hrec[s, :]
        Ytd[i, :] .= real.(P.fd_observe(md, xs, nothing))
    end
    e = Dict(q => maximum(abs.(Ytd[:, r] .- Yfs[:, r])) / peakfs[q] for (q, r) in qty)
    errs[string(dt)] = Dict("errors" => e, "hht_seconds" => secs, "steps" => N - 1)
    @printf("HHT dt = %.5f s: e_N %.2e e_M %.2e e_p %.2e (%.0f s)\n", dt, e["N"], e["M"], e["p"], secs)
    if N == 16384
        th = lay.theta; j = argmax(vec(maximum(abs, Yfs[:, lay.N]; dims=1))); jm = argmax(vec(maximum(abs, Yfs[:, lay.M]; dims=1)))
        jp = argmax(vec(maximum(abs, Yfs[:, lay.p]; dims=1)))
        tt = (0:4095) .* spec0.dt
        save_csv("b_timedomain_histories", ["t", "N_fs", "N_td", "M_fs", "M_td", "p_fs", "p_td"],
                 [collect(tt), Yfs[:, lay.N[j]], Ytd[:, lay.N[j]], Yfs[:, lay.M[jm]], Ytd[:, lay.M[jm]], Yfs[:, lay.p[jp]], Ytd[:, lay.p[jp]]])
        out["history_angles"] = Dict("N" => th[j], "M" => th[jm], "p" => lay.theta_wall[jp])
    end
end
out["td_vs_fs"] = errs
ks = sort(collect(keys(errs)); by=x -> parse(Float64, x), rev=true)
rates = Dict(q => log2(errs[ks[2]]["errors"][q] / errs[ks[3]]["errors"][q]) for q in keys(qty))
out["rate_finest_pair"] = rates
out["b_pass"] = all(errs[ks[3]]["errors"][q] <= 0.02 for q in keys(qty))
out["rate_pass"] = all((errs[ks[2]]["errors"][q] <= 1e-4) || abs(rates[q] - 2) <= 0.3 for q in keys(qty))
# A(c2): doubled window
let
    N2 = 8192; TW2 = 2TW
    spec_f = collect(0:N2÷2) ./ TW2
    kb = [k for k in 2:length(spec_f) if spec_f[k] <= FMAX + 1e-12]
    H2 = zeros(ComplexF64, length(spec_f), lay.p[end])
    for k in kb
        w = 2pi * spec_f[k]; inc = vertical_body(soil, w; kind=:SV, hydraulic=IMPERMEABLE)
        u0 = zeros(ComplexF64, md.dm.n); P.nodal_incident!(u0, md.mesh, md.dm, lnodes, inc; ps=md.ps)
        S = K .- (im * w) .* C .- w^2 .* M; F = (BK .- (im * w) .* BC .- w^2 .* BM) * u0
        H2[k, :] .= P.fd_observe(md, T * (lu(Tt * S * T) \ (Tt * F)), inc)
    end
    sp2 = P.record_spectrum(ricker.((0:N2-1) .* (TW2 / N2), FC, T0), TW2 / N2; N=N2)
    Y2 = P.synthesize(H2, sp2)
    out["c2_window_doubling"] = Dict(q => maximum(abs.(Y2[1:4096, r] .- Yfs[:, r])) / peakfs[q] for (q, r) in qty)
    @printf("A(c2) window doubling: %s\n", string(out["c2_window_doubling"]))
end
out["peak_rss_gib"] = peak_rss_gib()
save("A_b_timedomain", out)
