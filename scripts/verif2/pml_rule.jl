# ER5: PML layer rule on the production lined-tunnel models.
# Rayleigh input (run_tunnel, PML thickness 20R, profile of Eq. 11), H/R = 2, bonded, impermeable lining:
#   L_w/R = 100, k_D = 1e-5 and 1e-3, fine mesh (level 3 of richardson.jl: Nth 192, wall R/400): Npml 10/20/40, c_p 30 and 0;
#   L_w/R = 10, k_D = 1e-5, level-2 mesh (hmax 0.83 m): Npml 10/20/40, c_p 0 and 30;
#   PML k sensitivity: design k = fast-P wavenumber instead of the Rayleigh k; domain doubling (20R -> 40R, same layer size).
# Plane body waves (g70 application models, vertical SV and fast P, f = 0.33 and 3.3 Hz, k_D = 1e-5, impermeable, level 0):
#   Npml 10/20/40 and the generator value (>= 32), c_p = 0 (production) and c_p = 30.
# Usage: julia pml_rule.jl rayleigh | body
include(joinpath(@__DIR__, "tunnel_levels.jl"))
const SETP = isempty(ARGS) ? "rayleigh" : ARGS[1]
SETP == "body" && include(joinpath(@__DIR__, "..", "..", "test", "g70_body_common.jl"))

wallpk(r) = Dict("p_total" => maximum(abs, r.p), "p_induced" => maximum(abs, r.p .- r.pinc), "N" => maximum(abs, r.N), "M" => maximum(abs, r.M))
function curves_of(r)
    Dict("p_total" => r.p, "p_induced" => r.p .- r.pinc, "N" => r.N, "M" => r.M)
end
function compare(a, b)   # a against reference b, same mesh interior => same samples
    Dict(q => Dict("peak_change" => (maximum(abs, a[q]) - maximum(abs, b[q])) / maximum(abs, b[q]),
                   "curve_change" => maximum(abs, a[q] .- b[q]) / maximum(abs, b[q])) for q in keys(b))
end

function rayleigh_set()
    out = Dict{String,Any}()
    fname = "pml_rayleigh.json"
    isfile(joinpath(OUT, fname)) && (out = copy(JSON3.read(read(joinpath(OUT, fname), String), Dict{String,Any})))
    runs = Any[]
    for kD in (1e-5, 1e-3), cp in (30.0, 0.0), np in (10, 20, 40)
        push!(runs, (; key=@sprintf("LR100_kD%g_cp%g_N%d", kD, cp, np), kD, LR=100.0, l=3.0, np, cp, kp=false, dom=1.0))
    end
    for cp in (0.0, 30.0), np in (10, 20, 40)
        push!(runs, (; key=@sprintf("LR10_kD1e-05_cp%g_N%d", cp, np), kD=1e-5, LR=10.0, l=2.0, np, cp, kp=false, dom=1.0))
    end
    push!(runs, (; key="LR100_kD1e-05_cp30_N20_kfastP", kD=1e-5, LR=100.0, l=3.0, np=20, cp=30.0, kp=true, dom=1.0))
    push!(runs, (; key="LR10_kD1e-05_cp0_N20_kfastP", kD=1e-5, LR=10.0, l=2.0, np=20, cp=0.0, kp=true, dom=1.0))
    push!(runs, (; key="LR100_kD1e-05_cp30_N20_dom2", kD=1e-5, LR=100.0, l=3.0, np=20, cp=30.0, kp=false, dom=2.0))
    push!(runs, (; key="LR10_kD1e-05_cp0_N20_dom2", kD=1e-5, LR=10.0, l=2.0, np=20, cp=0.0, kp=false, dom=2.0))
    for r in runs
        haskey(out, r.key) && continue
        kpml = nothing
        if r.kp
            soil = P.production_material(kD=r.kD); w = P.omega_for_k(soil, 2pi / (r.LR * R); hydraulic=:sealed)
            kpml = minimum(real(P.body_wavenumber(t[2])) for t in P.mode_table(soil, w) if abs(t[2]) > 0)
        end
        s = solve_level(r.kD, r.l; LR=r.LR, Npml=r.np, reach=r.cp, kpml, dom=r.dom)
        rr = s.raw
        out[r.key] = Dict("run" => Dict(pairs(r)), "ndof" => s.ndof, "nel" => s.nel, "solve_s" => s.solve_s, "maxrss_GB" => s.maxrss_GB,
            "pml_beta" => cz(s.pml.beta), "kpml" => kpml, "peaks" => wallpk(rr),
            "curves" => Dict(q => Dict("re" => real.(v), "im" => imag.(v)) for (q, v) in curves_of(rr)),
            "normalised_peaks" => Dict(q => maximum(abs, v) for (q, v) in s.curves))
        @printf("%-34s ndof %7d solve %5.1fs rss %.1fG  p_ind %.6e N %.6e M %.6e\n", r.key, s.ndof, s.solve_s, s.maxrss_GB,
                out[r.key]["peaks"]["p_induced"], out[r.key]["peaks"]["N"], out[r.key]["peaks"]["M"]); flush(stdout)
        save_json(fname, out)
    end
end

function body_set()
    out = Dict{String,Any}(); fname = "pml_body.json"
    isfile(joinpath(OUT, fname)) && (out = copy(JSON3.read(read(joinpath(OUT, fname), String), Dict{String,Any})))
    for fam in ("SV", "fastP"), f in (0.33, 3.3)
        c = (; family=fam, f, conductivity=1e-5, hydraulic="impermeable")
        fx = application_fixture(c)
        base = study_mesh_input((; family="Rayleigh", hydraulic=c.hydraulic), fx, 0)
        k0 = base.kwargs
        for cp in (0.0, 30.0)
            pml = P.design_body_pml(fx.full, fx.omega; x0=k0.Lx, y0=-k0.Ly, L=k0.Lpml, reach=cp)
            ngen = max(k0.Npml, ceil(Int, sqrt(abs(pml.beta))))
            for np in sort(unique([10, 20, 40, ngen]))
                key = @sprintf("%s_f%g_cp%g_N%d", fam, f, cp, np)
                haskey(out, key) && continue
                cp == 30.0 && !(np in (20, 40)) && continue
                mesh = P.opening_mesh(; merge(k0, (; Npml=np))...)
                GC.gc(); t = time()
                r = P.run_geometry(; soil=fx.full, liner=fx.liner, omega=fx.omega, inc=fx.incfull, mesh, pml, hydraulics=fx.hydraulics,
                                   backend=:mumps, verbose=false)
                ob = only(r.observations); w = ob.wall; l = ob.liner
                pinc = [P.field(fx.incfull, STUDY_R * cos(th), -2STUDY_R + STUDY_R * sin(th)).p for th in w.theta]
                cv = Dict("p_total" => w.p, "p_induced" => w.p .- pinc, "N" => l.N, "M" => l.M)
                out[key] = Dict("family" => fam, "f" => f, "cp" => cp, "Npml" => np, "Npml_generator" => ngen, "ndof" => r.ndof,
                    "elements" => size(mesh.E, 2), "elapsed_s" => time() - t, "maxrss_GB" => rss_GB(), "pml_beta" => cz(pml.beta),
                    "Lpml" => k0.Lpml, "Lx" => k0.Lx, "Ly" => k0.Ly, "hmax" => k0.hmax, "free_residual" => r.free_residual,
                    "regime" => Dict(pairs(P.regime(fx.full, fx.omega, STUDY_R, 2pi / real(fx.incfull.k)))),
                    "peaks" => Dict(q => maximum(abs, v) for (q, v) in cv),
                    "curves" => Dict(q => Dict("re" => real.(v), "im" => imag.(v)) for (q, v) in cv))
                @printf("%-26s ndof %7d %5.1fs rss %.1fG  p_ind %.6e N %.6e M %.6e\n", key, r.ndof, time() - t, rss_GB(),
                        out[key]["peaks"]["p_induced"], out[key]["peaks"]["N"], out[key]["peaks"]["M"]); flush(stdout)
                save_json(fname, out)
            end
        end
    end
end
SETP == "rayleigh" ? rayleigh_set() : SETP == "body" ? body_set() : error("set")
