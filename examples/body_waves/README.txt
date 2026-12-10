Body-wave and general-geometry problem files (schema "porowave-problem/2")

  julia --project=../.. ../../bin/porowave.jl validate rectangle_SV.json
  julia --project=../.. ../../bin/porowave.jl run rectangle_SV.json --out out_rectangle

rectangle_SV.json      rectangular lined opening under a vertically incident SV wave and its surface reflection
twin_2.5D_*.json       two lined circular tunnels at centre spacing 2.5 diameters (P wave or Rayleigh wave)
twin_4D_*.json         the same at centre spacing 4 diameters

Conventions: time factor exp(-i omega t); compression-positive pore pressure p. The body-wave amplitude is the solid
displacement at the coordinate origin. "vertical_body" is an upward vertical P or SV wave together with its exact
reflection at the surface (not oblique incidence). The hydraulic condition of the incident field must match that of
the ground surface ("sealed" = impermeable, "drained" = free-draining). The liners are elastic and bonded, with
E_liner / E_ground = 100 and t / R = 0.05; the ground is the reference soil with k_D = 1e-3 m/s.

Gmsh meshes: replace mesh.generator by mesh.gmsh (path to a .msh file) and keep the opening and box data in
mesh.params. Every element needs a Q9 soil or liner physical group and one of the distinct surface groups interior,
layer, exterior and pml; the edge groups outer, surface (half-space), wall_i, liner_outer_i and liner_inner_i are
required. Bonded interfaces share nodes; a full-slip interface has coincident paired nodes. Only closed, conforming
Q9 meshes with positive Jacobians are accepted.

Sharp corners (rectangle) have no converged peak stress; report liner forces on sections away from the corners.
