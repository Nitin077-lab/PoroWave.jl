# ER7: solution verification with six mesh levels (refinement ratio sqrt(2)) for the lined tunnel at H/R = 2,
# chi_R = 0.027 and 2.7, Rayleigh wave, L_w/R = 100; least-squares GCI after Eca & Hoekstra (2014).
# Levels 1, 2, 3 are exactly those of porowave_paper/scripts/runs/richardson.jl (Tables S31, S32); levels 1.5, 2.5 and
# 3.5 are the same rule at the intermediate exponents (Nth, Nl, Npml rounded). Solver: symmetric MUMPS for every level.
# Usage: julia gci4.jl CASE   (CASE = h2_kD1e-5 | h2_kD1e-3)
include(joinpath(@__DIR__, "tunnel_levels.jl"))
function main()
    case = isempty(ARGS) ? "h2_kD1e-5" : ARGS[1]
    kD = case == "h2_kD1e-5" ? 1e-5 : case == "h2_kD1e-3" ? 1e-3 : error("case")
    fname = "gci4_$(case).json"
    lv = Dict{String,Any}()
    isfile(joinpath(OUT, fname)) && (lv = copy(JSON3.read(read(joinpath(OUT, fname), String), Dict{String,Any})))
    # sequence "scaled": Npml follows the level rule (5, 7, 10, 14, 20, 28) as in Tables S31-S32;
    # sequence "pml40": Npml = 40 on every level, so that only the interior discretisation changes.
    for seq in ("scaled", "pml40"), l in LEVELS
        key = seq * "_" * string(l); haskey(lv, key) && continue
        s = solve_level(kD, l; Npml=seq == "pml40" ? 40 : nothing)
        pk = Dict(q => maximum(abs, s.curves[q]) for q in keys(s.curves))
        lv[key] = Dict("sequence" => seq, "level" => l, "mesh" => Dict(pairs(s.mesh)), "ndof" => s.ndof, "nel" => s.nel, "solve_s" => s.solve_s,
                       "total_s" => s.total_s, "maxrss_GB" => s.maxrss_GB, "peak" => pk,
                       "curve_re" => Dict(q => real.(s.curves[q]) for q in keys(s.curves)),
                       "curve_im" => Dict(q => imag.(s.curves[q]) for q in keys(s.curves)))
        @printf("%s %s level %.1f ndof %d nel %d solve %.1fs rss %.1fG  N %.6f M %.7f p %.6f dd %.6f\n", case, seq, l, s.ndof, s.nel,
                s.solve_s, s.maxrss_GB, pk["N"], pk["M"], pk["p"], pk["dd"]); flush(stdout)
        save_json(fname, lv)
    end
    # incident-field reproduction (no opening) on the same mesh rule: interior total field vs the closed form
    for l in (2.0, 3.0, 3.5)
        key = "freefield_" * string(l); haskey(lv, key) && continue
        try
        soil = P.production_material(kD=kD); k = 2pi / (100.0 * R); w = P.omega_for_k(soil, k; hydraulic=:sealed)
        inc = P.rayleigh(soil, w; ux0=UX0, hydraulic=:sealed); L = level(l); s = 2^(l - 1)
        mk = (R=0.0, h=4.0, Ls=3.0, Nth=L.Nth, hmax=min(L.hmax, 100R / 12 / s), a=10R, d=4.0 + 10R, Lx=20R, Ly=4.0 + 20R,
              Lpml=20R, Npml=L.Npml, gout=L.gout)
        pml = P.design_pml(x0=mk.Lx, y0=-mk.Ly, L=mk.Lpml, k=k, xref=mk.Lx)
        res = P.run_tunnel(soil=soil, omega=w, inc=inc, meshkw=mk, pml=pml, hyd_surface=:sealed, verbose=false, backend=:mumps)
        fe = P.freefield_errors(res, inc)
        lv[key] = Dict("level" => l, "ndof" => res.ndof, "interior_rel" => fe.interior_rel, "exterior_rel" => fe.exterior_rel,
                       "p_interior_rel" => fe.p_interior_rel)
        @printf("%s free field level %.1f: interior U %.2e  exterior U %.2e  interior p %.2e\n", case, l, fe.interior_rel, fe.exterior_rel, fe.p_interior_rel)
        save_json(fname, lv)
        catch err
            println("free field level $l failed: ", sprint(showerror, err))
        end
    end
    println("levels done")
end
main()
