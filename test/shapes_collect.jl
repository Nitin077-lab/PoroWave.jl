# Shapes S5: collect verdicts, convergence tables and finest-level curves into one folder (JSON + CSV).
# SHAPES_ROOT = campaign results root (holding S1, S2, S3); SHAPES_OUT = output folder.
include(joinpath(@__DIR__, "shapes_common.jl"))
using Printf
const R0 = ENV["SHAPES_ROOT"]; const OUT = ENV["SHAPES_OUT"]; mkpath(OUT)
rd(p) = (f = joinpath(R0, p); isfile(f) ? JSON3.read(read(f, String)) : nothing)
cv(v) = [complex(z[1], z[2]) for z in v]

function csv(name, header, cols)
    open(joinpath(OUT, name), "w") do io
        println(io, join(header, ","))
        for i in eachindex(cols[1]); println(io, join([@sprintf("%.10g", c[i]) for c in cols], ",")); end
    end
end

summary = Dict{String,Any}()
summary["S0_geometry"] = rd("S0/shapes_S0_geometry.json")
summary["S1_mesh_audit"] = rd("S1/shapes_S1_mesh_audit.json")
summary["D0_old_mesh_audit"] = rd("S2/shapes_D0_old_mesh_audit.json")
summary["a_inglis"] = rd("S2/static/S2a_inglis_verdict.json")
summary["b_independent"] = rd("S2/S2b_independent_verdict.json")
for f in readdir(joinpath(R0, "S2", "static")); endswith(f, "_convergence.json") && (summary["static_" * replace(f, "_convergence.json" => "")] = rd("S2/static/" * f)); end
summary["dynamic_assessment"] = rd("S3/S4_dynamic_assessment.json")
write_atomic_result(joinpath(OUT, "summary.json"), summary)

# dynamic curves at rho = 1.6 (declared finest, addendum 1) and at the finest completed level; default observer
# (Nr, Mr, recovered wall hoop) with the direct sections as diagnostic columns
for key in ("hs_sv", "hs_ray", "rr05_sv", "ci_sv", "hs_kd3_imp", "hs_kd3_drn", "ci_gen"), rho in (1.0, 1.6, 2.5)
    r = rd("S3/dynamic/$(key)_$(rho).json"); (r === nothing || !haskey(r, :Nr)) && continue
    tag = key == "ci_gen" ? "Nth256" : "rho$(rho)"
    N = cv(r.Nr); M = cv(r.Mr); p = cv(r.p); h = cv(r.hoop_r); Nd = cv(r.N); Md = cv(r.M); hd = cv(r.hoop)
    csv("dyn_$(key)_$(tag).csv", ["s_wall", "s_mid", "x_mid", "y_mid", "absN", "absM", "absp_wall", "abshoop_wall", "reN", "imN", "reM", "imM", "rep", "imp",
            "absN_direct", "absM_direct", "abshoop_direct"],
        [collect(r.s), collect(r.s_mid), collect(r.x_mid), collect(r.y_mid), abs.(N), abs.(M), abs.(p), abs.(h), real.(N), imag.(N), real.(M), imag.(M), real.(p), imag.(p),
            abs.(Nd), abs.(Md), abs.(hd)])
end
# rounded-rectangle static diagnosis curves (graded vs ungraded, all levels)
for fam in ("graded", "ungraded"), load in ("uniaxial", "shear")
    rows = [rd("S2/static/diag_$(fam)_$(load)_$(rho).json") for rho in LEVELS]; any(isnothing, rows) && continue
    all(r -> haskey(r, :Nr), rows) || continue
    csv("static_rr05_$(fam)_$(load).csv", vcat(["s_wall"], ["N_rho$(r.rho)" for r in rows], ["M_rho$(r.rho)" for r in rows], ["hoop_rho$(r.rho)" for r in rows]),
        vcat([collect(rows[1].s)], [collect(r.Nr) for r in rows], [collect(r.Mr) for r in rows], [collect(r.hoop_r) for r in rows]))
end
# independent comparison curves (finest)
for tag in ("hs", "rr05"), limit in ("drained", "ideal_undrained"), load in ("shear", "uniaxial")
    a = rd("S2/static/indep_$(tag)_$(limit)_$(load)_2.5.json")
    lv = [l for l in 0:5 if rd("S2/indep/$(tag)_$(limit)_$(load)_h$(l).json") !== nothing]
    (a === nothing || isempty(lv)) && continue
    b = rd("S2/indep/$(tag)_$(limit)_$(load)_h$(lv[end]).json"); haskey(b.rows[1], :N_spr) || continue
    rs = [q.s for q in b.rows]; idx = [argmin(abs.(rs .- s)) for s in a.s]
    csv("indep_$(tag)_$(limit)_$(load).csv", ["s_wall", "N_PW", "N_ind", "M_PW", "M_ind", "hoop_PW", "hoop_ind", "N_PW_direct", "N_ind_pointwise", "hoop_PW_direct", "hoop_ind_pointwise"],
        [collect(a.s), collect(a.Nr), [b.rows[i].N_spr for i in idx], collect(a.Mr), [b.rows[i].M_spr for i in idx], collect(a.hoop_r), [b.rows[i].hoop_spr for i in idx],
         collect(a.N), [b.rows[i].N for i in idx], collect(a.hoop), [b.rows[i].hoop for i in idx]])
end
println("collected into ", OUT)
