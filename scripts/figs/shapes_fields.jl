# Field output of the shapes demonstration (Figures 2 and 8 of the paper): horseshoe (hs_sv) or circle (ci_sv) of equal area,
# finest dynamic level rho = 1.6, vertical SV at 0.33 Hz, kD = 1e-5 m/s, impermeable lining and surface. The problem
# file and Gmsh mesh are those of the stored campaign (copied, not regenerated); one harmonic solve, then export of the
# mesh, the nodal pore pressure and the lining forces (default general-wall observer) along the lining.
# Usage (PW_SRC = root of the PoroWave source tree): POROWAVE_RESULTS=<out> julia --project=. shapes_fields.jl <meshdir> hs_sv|ci_sv
include(joinpath(ENV["PW_SRC"], "test", "shapes_common.jl"))
using Serialization
const MDIR = ARGS[1]; const KEY = ARGS[2]; const RHO = 1.6
P.load_solver_backend(:mumps)
g = KEY == "hs_sv" ? horseshoe_geometry() : circle_geometry()
pfile = joinpath(MDIR, "$(KEY)_$(RHO)_problem.json")
prob = P.Problem(pfile)
t0 = time(); sol = P.solve(prob); tsolve = time() - t0
r = sol.raw; m = r.mesh; o = only(m.info[:openings])
path = P.opening_path(opening_nt(g))
st = sort!(unique!(vcat(collect(range(0, path.L; length=721)[1:end-1]), [j.s for j in path.joins])))
rec = P.curved_beam_recovered(m, r.dm, r.mats, r.x; path, tl=o.tl, elements=m.info[:liner_elements][1], outer_set=:liner_outer_1, s=st)
wall = P.boundary_samples(m, r.dm, r.mats, r.x; set=:wall_1, mat=1, path, s=st, ps=r.ps)
xy = [P.path_eval(path, s).x for s in st]
nn = size(m.X, 2)
p = fill(NaN + NaN * im, nn)
for k in 1:nn
    r.dm.P[k] > 0 && (p[k] = r.x[r.dm.P[k]] * r.ps)
end
soil = P.production_material(kD=1e-5)
w = 2pi * 0.33
rho_sat = (1 - soil.n) * soil.rho_s + soil.n * soil.rho_f
kS = w * sqrt(rho_sat / soil.G)
out = Dict{String,Any}("key" => KEY, "rho" => RHO, "X" => Matrix(m.X), "E" => Matrix(m.E), "mat" => collect(m.mat), "region" => String.(m.region),
    "p" => p, "s" => st, "x_wall" => first.(xy), "y_wall" => last.(xy), "joins" => [j.s for j in path.joins], "perimeter" => path.L,
    "center" => collect(path.center), "area" => path.area, "N" => rec.N, "M" => rec.M, "p_wall" => wall.p, "tl" => o.tl,
    "G" => soil.G, "kS" => kS, "omega" => w, "elements" => size(m.E, 2), "solve_s" => tsolve, "peak_rss_gib" => Sys.maxrss() / 2^30)
serialize(joinpath(RESULTS, "fig_shapes_$(KEY).jls"), out)
@printf("%s: %d elements, solve %.1f s, |N|max %.6g |M|max %.6g |p_wall|max %.6g, kS %.5g\n", KEY, size(m.E, 2), tsolve,
        maximum(abs, rec.N), maximum(abs, rec.M), maximum(abs, wall.p), kS)
