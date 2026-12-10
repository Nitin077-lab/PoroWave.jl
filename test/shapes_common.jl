# Shared definitions of the general-shape campaign (protocol: porowave_paper/data/shapes/PROTOCOL.md).
include(joinpath(@__DIR__, "common.jl"))
using SHA

const SHAPES_SCRIPT = joinpath(ROOT, "scripts", "gmsh_general_openings.py")
const LEVELS = (1.0, 1.5, 2.0, 2.5)                 # refinement factors rho (h_i/h_1 = rho_max/rho_i), static
const LEVELS_DYN = (0.8, 1.0, 1.25, 1.6)            # dynamic (protocol addendum 1: memory budget)
# SHAPES_LINER = reference (default: t = 0.1 m, E_l = 100 E_d) | concrete (review, Nov 2026: t = 0.3 m, E_l = 30 GPa)
const SHAPES_LINER = get(ENV, "SHAPES_LINER", "reference")
SHAPES_LINER in ("reference", "concrete") || error("SHAPES_LINER must be reference or concrete")
const T_LINING = SHAPES_LINER == "concrete" ? 0.3 : 0.1
const LTAG = SHAPES_LINER == "concrete" ? "_concrete" : ""
const H_CENTROID = 4.0                             # H/R = 2 with R = 2 m (equal-area circle)
const R_EQ = 2.0

"Horseshoe of unit crown radius (depth = r, Ri = 3r, rc = r/4, straight walls) scaled to the area of the R = 2 m circle."
function horseshoe_geometry(; H=H_CENTROID, rc=0.25, Ri=3.0, Rw=nothing)
    # revision R1 (Dec 2026): rc, Ri, Rw (multiples of the crown radius) select alternative profiles; defaults = paper
    unit = P.horseshoe_path((0.0, 0.0), 1.0; depth=1.0, Ri, rc, Rw=Rw === nothing ? Inf : Rw)
    r = sqrt(pi * R_EQ^2 / unit.area); cy = -H - r * unit.center[2]
    (; type="horseshoe", center=[0.0, cy], r, depth=r, Ri=Ri * r, rc=rc * r, Rw=Rw === nothing ? nothing : Rw * r)
end
rounded_geometry(rf; a=2.0, b=1.5, cy=-H_CENTROID) = (; type="rounded_rectangle", center=[0.0, cy], a, b, rf)
circle_geometry(; R=R_EQ, cy=-H_CENTROID) = (; type="circle", center=[0.0, cy], R)
ellipse_geometry(; a=2.0, b=1.0, cy=0.0) = (; type="ellipse", center=[0.0, cy], a, b)

"Opening specification (PoroWave problem-file form) of a shape record."
function opening_dict(g; tl=T_LINING, slip=false, Ls=3.0)
    d = Dict{String,Any}("center" => g.center, "tl" => tl, "Nth" => 64, "Nl" => 4, "Ls" => Ls, "slip" => slip)
    if g.type == "horseshoe"
        merge!(d, Dict("shape" => "horseshoe", "R" => g.r, "profile" => Dict("depth" => g.depth, "Ri" => g.Ri, "rc" => g.rc, "Rw" => g.Rw)))
    elseif g.type == "rounded_rectangle"
        merge!(d, Dict("shape" => "rounded_rectangle", "R" => g.a, "aspect" => g.b / g.a, "fillet" => g.rf, "Nth" => 64))
    elseif g.type == "circle"
        merge!(d, Dict("shape" => "circle", "R" => g.R))
    else
        merge!(d, Dict("shape" => "ellipse", "R" => g.a, "aspect" => g.b / g.a))
    end
    d
end
opening_nt(g; kw...) = P.opening_spec((; (Symbol(k) => (k == "center" ? Tuple(v) : k == "shape" ? Symbol(v) : v) for (k, v) in opening_dict(g; kw...))...))

"Base mesh rule (rho = 1); every length scales with 1/rho."
function base_mesh_rule(; h_max=0.1, theta_e=2pi / 96, h_jump=0.02, growth=1.15, Nl=4, Tb=0.4, first=0.01, layers=12, wall_first=nothing)
    (; wall=Dict("h_max" => h_max, "theta_e" => theta_e, "h_jump" => h_jump, "growth" => growth), Nl,
       band=Dict("thickness" => Tb, "first" => wall_first === nothing ? first : wall_first, "layers" => layers))
end

"Write the generator spec and run Gmsh (needs Gmsh). Returns (msh, design)."
function generate_mesh(dir, name, g, rule, domain; rho, tl=T_LINING, slip=false)
    mkpath(dir)
    spec = Dict("shape" => Dict(string(k) => v for (k, v) in pairs(g)), "tl" => tl, "slip" => slip, "wall" => rule.wall,
        "liner_layers" => rule.Nl, "band" => rule.band, "domain" => domain, "level_factor" => rho)
    sp = joinpath(dir, name * ".spec.json"); open(io -> JSON3.write(io, spec), sp, "w")
    msh = joinpath(dir, name * ".msh")
    # hard 8 GB address-space cap on the mesher (single-thread BLAS); a failure is an error, not a fallback
    isfile(msh) || run(`sh -c "ulimit -v 8000000; OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python3 $SHAPES_SCRIPT $sp $msh"`)
    design = JSON3.read(read(replace(msh, ".msh" => ".design.json"), String))
    msh, design
end

"Static outer domain: circle R_out about the bounding-box centre, geometric rays."
static_domain(; R_out, cells=22, ratio=1.2, center=nothing) = Dict{String,Any}("type" => "static", "R_out" => R_out, "cells" => cells, "ratio" => ratio, "center" => center)
scaled_static(dom, rho) = merge(dom, Dict("cells" => round(Int, dom["cells"] * rho), "ratio" => dom["ratio"]^(1 / rho)))

"Uniform plane-strain far field: displacement of the stress state (sxx, syy, sxy) without the opening."
function farfield_displacement(x, y; G, nu, stress)
    sx, sy, txy = stress; E = 2G * (1 + nu)
    exx = (1 + nu) / E * ((1 - nu) * sx - nu * sy); eyy = (1 + nu) / E * ((1 - nu) * sy - nu * sx); exy = txy / (2G)
    [exx * x + exy * y, exy * x + eyy * y]
end

"Mesh audit against the Julia wall path: wall/intrados nodes on the exact curves, normal radial lines, Jacobians."
function audit_mesh(mesh, o)
    path = P.opening_path(o); dwall = 0.0; dinner = 0.0
    for k in mesh.sets[:wall]; dwall = max(dwall, abs(P.path_project(path, mesh.X[:, k]).d)); end
    if o.tl > 0
        for k in mesh.sets[:liner_inner]; dinner = max(dinner, abs(P.path_project(path, mesh.X[:, k]).d + o.tl)); end
    end
    jr = P.check_jacobians(mesh.X, mesh.E, collect(axes(mesh.E, 2)))
    (; wall_offset_max=dwall, intrados_offset_error_max=dinner, min_jacobian_ratio=jr, elements=size(mesh.E, 2), nodes=size(mesh.X, 2))
end

cabs(v) = abs.(v)
"Peak modulus and its station."
peak(s, v) = (i = argmax(abs.(v)); (; value=abs(v[i]), s=s[i]))
"Values of the sampled curve at the requested stations (exact station match required)."
function at_stations(s, v, targets; L)
    [v[argmin([abs(mod(si - t + L / 2, L) - L / 2) for si in s])] for t in targets]
end
