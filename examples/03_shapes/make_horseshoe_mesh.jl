# Horseshoe liner of the paper (Section 6.4): Gmsh mesh and problem file. Needs Python 3 with the gmsh package
# (pip install gmsh). Run from this folder:
#   julia --project=../.. make_horseshoe_mesh.jl          writes horseshoe.spec.json, horseshoe.msh, horseshoe_sv.json
# then from the repository root:
#   julia --project=. bin/porowave.jl run examples/03_shapes/horseshoe_sv.json --out out/horseshoe
using PoroWave, JSON3
const P = PoroWave
const ROOT = normpath(joinpath(@__DIR__, "..", ".."))

# Horseshoe of crown radius r: invert radius Ri = 3r, fillet radius rc = r/4, straight side walls, scaled to the area of
# a circle of radius 2 m, centroid 4 m deep (the shape of the paper).
unit = P.horseshoe_path((0.0, 0.0), 1.0; depth=1.0, Ri=3.0, rc=0.25)
r = sqrt(pi * 2.0^2 / unit.area); cy = -4.0 - r * unit.center[2]
shape = Dict("type" => "horseshoe", "center" => [0.0, cy], "r" => r, "depth" => r, "Ri" => 3r, "rc" => 0.25r, "Rw" => nothing)
opening = Dict("shape" => "horseshoe", "center" => [0.0, cy], "R" => r, "tl" => 0.1, "Nth" => 64, "Nl" => 4, "Ls" => 2.9,
               "slip" => false, "profile" => Dict("depth" => r, "Ri" => 3r, "rc" => 0.25r, "Rw" => nothing))

# box of the earthquake models; absorbing layers designed for the SV wave of the reference soil at f
f = 2.0
box = Dict{String,Any}("halfspace" => true, "a" => 8.0, "d" => 12.0, "top" => 12.0, "Lx" => 16.0, "Ly" => 20.0,
                       "Lpml" => 16.0, "hmax" => 0.8)
soil = production_material(kD=1e-5)
pml = P.design_body_pml(soil, 2pi * f; x0=box["Lx"], y0=-box["Ly"], L=box["Lpml"], reach=0.0)
npml = max(20, ceil(Int, sqrt(abs(pml.beta))), ceil(Int, box["Lpml"] / box["hmax"]))

# mesh rule: wall stations every 2 pi/96 of turning and at most 0.1 m, nodes at the changes of curvature, a graded
# band of 12 element layers (first 0.01 m) in the ground next to the wall, 4 elements across the liner
path = P.opening_path(P.opening_spec((; center=(0.0, cy), shape=:horseshoe, R=r, tl=0.1, Nth=64, Nl=4, Ls=2.9,
                                       profile=Dict("depth" => r, "Ri" => 3r, "rc" => 0.25r, "Rw" => nothing))))
bb = [extrema(P.path_eval(path, s).x[i] for s in range(0, path.L; length=2001)) for i in 1:2]
spec = Dict("shape" => shape, "tl" => 0.1, "slip" => false,
            "wall" => Dict("h_max" => 0.1, "theta_e" => 2pi / 96, "h_jump" => 0.02, "growth" => 1.15), "liner_layers" => 4,
            "band" => Dict("thickness" => 0.4, "first" => 0.01, "layers" => 12),
            "domain" => merge(box, Dict("type" => "box", "Npml" => npml, "Ls" => 2.9, "patch_h" => 0.25, "patch_fixed" => false,
                                        "patch_center" => [(bb[1][1] + bb[1][2]) / 2, (bb[2][1] + bb[2][2]) / 2])),
            "level_factor" => 1.0)
open(io -> JSON3.write(io, spec), joinpath(@__DIR__, "horseshoe.spec.json"), "w")
python = get(ENV, "POROWAVE_PYTHON", "python3")
run(`$python $(joinpath(ROOT, "scripts", "gmsh_general_openings.py")) $(joinpath(@__DIR__, "horseshoe.spec.json")) $(joinpath(@__DIR__, "horseshoe.msh"))`)

problem = Dict{String,Any}("schema" => "porowave-problem/2",
    "meta" => Dict("name" => "Horseshoe liner under a vertically incident SV wave",
                   "description" => "Horseshoe of the paper (area of a 2 m circle, centroid 4 m deep), concrete liner 0.1 m, SV wave of 1 mm at 2 Hz."),
    "mesh" => Dict("gmsh" => "horseshoe.msh", "params" => merge(box, Dict("openings" => [opening], "Npml" => npml))),
    "materials" => Dict("ground" => Dict("type" => "Biot", "preset" => "production_material", "kD" => 1e-5),
                        "concrete" => Dict("type" => "Elastic", "E" => 2.6e9, "nu" => 0.2, "rho" => 2500.0)),
    "assign" => Dict("soil" => "ground", "liner" => "concrete"),
    "bcs" => [Dict("type" => "dirichlet", "set" => "outer"), Dict("type" => "sealed", "set" => "wall"),
              Dict("type" => "sealed", "set" => "surface")],
    "loading" => Dict("type" => "drm", "incident" => Dict("type" => "vertical_body", "mode" => "SV", "hydraulic" => "sealed", "amplitude" => 0.001)),
    "analysis" => Dict("type" => "harmonic", "f" => f), "pml" => Dict("reach" => 0.0, "attenuation" => 10.0),
    "outputs" => [Dict("type" => "summary"), Dict("type" => "wall"), Dict("type" => "liner")])
open(io -> JSON3.pretty(io, problem), joinpath(@__DIR__, "horseshoe_sv.json"), "w")
println("wrote horseshoe.spec.json, horseshoe.msh and horseshoe_sv.json (", npml, " elements across the absorbing layers)")
