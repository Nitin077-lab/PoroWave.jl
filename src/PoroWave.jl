"""
PoroWave: frequency-domain finite element program for undrained and partially drained seismic analysis of lined
openings in saturated ground. Mixed U-W-p elements for the complete Biot equations, exact free-field wave input
through the reduced-domain method, absorbing boundary zones, liners of general shape, equivalent-linear soil,
and checks of the model before the solve (`check_model`).
Nitin Tiwari, Safal Subedi, Sanjeev Khare, Nur Sazzad Hossain Chy, Oluwatosin Adekunle and Bijay Nepal.
"""
module PoroWave
using LinearAlgebra, SparseArrays, Printf

include("material.jl")
include("eql_material.jl")
include("shapes.jl")
include("element.jl")
include("mesh.jl")
include("mesh/edges.jl")
include("mesh/gmsh.jl")
include("mesh/smooth_shapes.jl")
include("mesh/wall_paths.jl")
include("mesh/openings.jl")
include("mesh/radial_design.jl")
include("mesh/resolution.jl")
include("pml.jl")
include("pml_policy.jl")
include("pml_resolution.jl")
include("incident.jl")
include("body_waves.jl")
include("layered.jl")
include("linear_backends.jl")
include("dofs.jl")
include("solve_cache.jl")
include("forward_error.jl")
include("hydraulics.jl")
include("equal_order.jl")
include("drm.jl")
include("relative_assembly.jl")
include("assembly_plan.jl")
include("postprocess.jl")
include("post/general_sections.jl")
include("post/normal_sections.jl")
include("post/curved_beam.jl")
include("post/grid_uncertainty.jl")
include("post/boundary_flux.jl")
include("interface_springs.jl")
include("cases.jl")
include("geometry_cases.jl")
include("timedomain.jl")
include("absorbing.jl")
include("signal.jl")
include("eql_curves.jl")
include("column.jl")
include("earthquake.jl")
include("model_checks.jl")
include("analytic_biot.jl")
include("conservation.jl")
include("conservative.jl")
include("curved_conservative.jl")
include("conservative_transient.jl")
include("conservative_radiation.jl")

include("problem/problem.jl")
include("solve/solve.jl")
include("post/vtu.jl")
include("cli/cli.jl")
include("problem/geometry_problem.jl")
include("problem/earthquake_problem.jl")
include("problem/static_verification.jl")

export AssemblyPlan, PointLocator, check_model, wave_numbers, LayeredGround, layered_wave,
       Problem, Solution, solve, validate_problem, EarthquakeProblem, run_earthquake, read_record, write_problem, to_json, fields_at, write_vtu,
       read_gmsh, write_msh, edge_elements, nodal_normals, wall_cell_resolution,
       Biot, Elastic, ViscoElastic, production_material, regime, tunnel_mesh, polar_mesh, rect_mesh, mesh_report,
       rayleigh, field, omega_for_k, PML, design_pml, design_rayleigh_pml, rayleigh_pml_policy, pml_stretch_resolution,
       BodyWave, plane_body, vertical_body, oblique_body, reflection_coefficients, vertical_energy_flux, design_body_pml,
       opening_mesh, run_geometry, UWQ8, ElasticQ8R, q8mesh,
       hydraulic_flexibility, leakance_from_flexibility, leaky_wall_matrix, gas_pressure, effective_fluid_modulus,
       skempton_B, undrained_bulk,
       record_spectrum, synthesize, interpolate_tf, ricker, EQBiot, DampedBiot, DarendeliCurves, TableCurves, GmaxScaled, gmax_factor,
       BiotColumn, column_solve, column_eql, ColumnField, fd_model, eq_mesh_kwargs, eql_tunnel, eql_zone_weights, eql_summary, eql_region_convergence,
       WallPath, circle_path, ellipse_path, rounded_rectangle_path, horseshoe_path, opening_path, path_eval, path_project,
       curved_beam_sections, curved_beam_barlow, curved_beam_recovered, boundary_recovered, wall_interpolate, boundary_samples, chord_convergence, general_lining_observations, grid_uncertainty
end
