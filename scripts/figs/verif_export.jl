# Geometry and exact references for the verification figure (Figure 5 of the paper), no FE solve:
#  - horseshoe wall stations (x, y) and curvature jumps for the independent static comparison (stations of the stored csv);
#  - ellipse (a = 2, b = 1 m) wall stations and the exact Inglis hoop stress for the stored finest-level static results.
# Usage (PW_SRC = root of the PoroWave source tree): julia --project=. verif_export.jl <indep csv> <inglis json> <out dir>
include(joinpath(ENV["PW_SRC"], "test", "shapes_common.jl"))
include(joinpath(ENV["PW_SRC"], "test", "reference", "inglis_independent.jl"))
using DelimitedFiles
indep, ingl, outdir = ARGS
S0 = 1e5; LOADS = Dict("shear" => (0.0, 0.0, S0), "uniaxial" => (0.0, -S0, 0.0))
# horseshoe
g = horseshoe_geometry(); path = P.opening_path(opening_nt(g))
A = readdlm(indep, ','; skipstart=1)
xy = [P.path_eval(path, s).x for s in A[:, 1]]
open(joinpath(outdir, "verif_hs_geometry.csv"), "w") do io
    println(io, "s,x,y")
    for (s, q) in zip(A[:, 1], xy); println(io, s, ",", q[1], ",", q[2]); end
end
open(joinpath(outdir, "verif_hs_joins.csv"), "w") do io
    println(io, "s,x,y")
    for j in path.joins; q = P.path_eval(path, j.s).x; println(io, j.s, ",", q[1], ",", q[2]); end
end
println("horseshoe: perimeter ", path.L, " centre ", path.center, " joins ", length(path.joins))
# ellipse
d = JSON3.read(read(ingl, String))
ge = ellipse_geometry(); pe = P.opening_path(opening_nt(ge; tl=0.0))
load = occursin("uniaxial", d["name"]) ? "uniaxial" : "shear"
open(joinpath(outdir, "verif_inglis.csv"), "w") do io
    println(io, "s,x,y,hoop_fe,hoop_exact")
    errs = Float64[]; ex = Float64[]
    for (s, h) in zip(d["s"], d["hoop"])
        w = P.path_eval(pe, s); e = IndependentInglis.wall_hoop(atan(w.x[2] / 1.0, w.x[1] / 2.0); a=2.0, b=1.0, stress=LOADS[load])
        push!(errs, abs(h - e)); push!(ex, e)
        println(io, s, ",", w.x[1], ",", w.x[2], ",", h, ",", e)
    end
    println("Inglis ", d["name"], ": peak error ", maximum(errs) / maximum(abs, ex))
end
