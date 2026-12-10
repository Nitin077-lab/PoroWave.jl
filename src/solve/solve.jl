# solve(::Problem) -> Solution: drives the verified `run_tunnel` unchanged and wraps its result; accessors for the wall
# fields, liner resultants and point values; JSON-ready dictionaries for the CLI outputs.
using Dates, SHA

struct Solution
    problem::Problem
    mesh::Mesh
    dm::DofMap
    mats::Vector{Any}
    x::Vector{ComplexF64}
    T::SparseMatrixCSC{Float64,Int}
    g::Vector{ComplexF64}
    ps::Float64
    omega::Float64
    inc::PlaneWave
    pml::PML
    inint::AbstractVector{Bool}       # node carries the total field (DRM interior) ; otherwise the scattered field
    raw::NamedTuple                   # the complete run_tunnel result
    timings::NamedTuple               # incident, setup, assemble, solve, total [s]
    cache::Dict{Symbol,Any}           # gradp, Wrec (computed on demand)
end

"""
    solve(prob::Problem; verbose=false) -> Solution

Frequency, incident Rayleigh wave, PML design and `run_tunnel` call of the problem definition. The wall fields,
liner resultants and raw solution are available through `PoroWave.wall(sol)`, `PoroWave.liner(sol)`, `fields_at(sol, points)`,
`sol.x` / `sol.dm` / `sol.mesh`. The final linear solution must pass the acceptance of `solve_constrained`
(finite values, componentwise backward error <= `max_backward_error`, default 1e-9); the measured values are in
`sol.raw.linear_solve` and in summary.json (`linear_solve`).
"""
function solve(prob::Problem; verbose::Bool=false, max_backward_error::Real=DEFAULT_MAX_BACKWARD_ERROR)
    t0 = time()
    soil = soil_material(prob); lin = liner_material(prob)
    omega = analysis_omega(prob)
    inc = rayleigh(soil, omega; hydraulic=prob.loading.incident.hydraulic, ux0=resolve_ux0(prob))
    pml = build_pml(prob, real(inc.k))
    t1 = time()
    s = prob.solver
    soil_eff = s.q8 ? UWQ8(soil) : soil
    lin_eff = s.q8 && lin !== nothing ? ElasticQ8R(lin) : lin
    ps = pressure_scale(prob)
    res = run_tunnel(soil=soil_eff, liner=lin_eff, omega=omega, inc=inc, hyd_surface=hydraulic_bc(prob, "surface"),
                     hyd_wall=hydraulic_bc(prob, "wall"), meshkw=mesh_kwargs(prob), pml=pml, ps=ps, nq=s.nq, verbose=verbose,
                     interface=interface_type(prob), q8=s.q8, wall_constraint=s.wall_constraint, backend=s.backend,
                     wall_leakance=wall_leakance(prob), max_backward_error=max_backward_error)
    tim = (; incident=t1 - t0, res.times..., total=time() - t0)
    Solution(prob, res.mesh, res.dm, res.mats, res.x, res.T, res.g, res.ps, omega, inc, pml, res.inint, res, tim, Dict{Symbol,Any}())
end

# ---------------------------------------------------------------------------------------------------------------------
# Accessors

"Recovered pressure gradient (ZZ patch recovery, 2 x Nn), cached; `nothing` when the soil has no pressure unknowns."
function gradp(sol::Solution)
    get!(sol.cache, :gradp) do
        m = sol.mats[1]
        (m isa Biot && haspdofs(m)) ? recover_gradp(sol.mesh, sol.dm, sol.mats, sol.x; ps=sol.ps) : nothing
    end
end

"""
    wall(sol; recovered=true)

Wall fields (`wall_fields` result: theta, ur, ut, wr_minus_ur, p, srr, stt, srt, stt_eff, stt_terz, ux, uy,
wr_rec_minus_ur). `recovered=true` adds the recovered relative normal flow from `recover_gradp`; `false` returns the
run_tunnel result unchanged. `nothing` for a free-field mesh (R = 0).
"""
function wall(sol::Solution; recovered::Bool=true)
    sol.raw.wall === nothing && return nothing
    gp = recovered ? gradp(sol) : nothing
    gp === nothing && return sol.raw.wall
    get!(sol.cache, :wall_rec) do
        wall_fields(sol.mesh, sol.dm, sol.mats, sol.x; ps=sol.ps, gradp=gp, omega=sol.omega)
    end
end

"Liner resultants (`liner_forces`: theta, N, M, V, rm) or `nothing` for an unlined tunnel."
liner(sol::Solution) = sol.raw.liner

"""
    fields_at(sol, points; total=true) -> Vector

Fields at physical points `[(x, y), ...]`: named tuples (x, y, U, W, p, s2, st, region, element, total) or `nothing`
outside the mesh. With `total=true` the incident field is added in the exterior and PML regions (the FE carries the
scattered field there); in the DRM layer elements the nodal values mix both fields and nothing is added
(`total == false` in the result marks such points).
"""
function fields_at(sol::Solution, points; total::Bool=true)
    L = get!(() -> PointLocator(sol.mesh), sol.cache, :locator)::PointLocator
    map(points) do pt
        px, py = pt
        loc = locate(L, px, py)
        loc === nothing && return nothing
        e, xi, eta = loc
        m = sol.mats[sol.mesh.mat[e]]
        f = point_fields(sol.mesh.X[:, sol.mesh.E[:, e]], m, local_solution(sol.dm, sol.mesh, sol.x, e, m), xi, eta; ps=sol.ps)
        reg = sol.mesh.region[e]
        U, W, p, s2, st = f.U, f.W, f.p, f.s2, f.st
        istot = reg === :interior
        if total && reg in (:exterior, :pml)
            fi = field(sol.inc, f.x, f.y)
            U = U .+ fi.U; W = W .+ fi.W; p = p + fi.p
            s2 = s2 .+ fi.s2; st = st .+ fi.st
            istot = true
        end
        (; x=f.x, y=f.y, U, W, p, s2, st, region=reg, element=e, total=istot)
    end
end

"Regime numbers (omega/omega_c, chi_R, delta/R, ...) of the soil at the analysis frequency; `nothing` for elastic soil."
function regime(sol::Solution)
    soil = soil_material(sol.problem)
    (soil isa Biot && tunnel_R(sol.problem) > 0) || return nothing
    regime(soil, sol.omega, tunnel_R(sol.problem), 2pi / real(sol.inc.k))
end

# ---------------------------------------------------------------------------------------------------------------------
# JSON-ready dictionaries (complex vectors as {"re": [...], "im": [...]})

cvec(z::AbstractVector) = Dict{String,Any}("re" => [real(v) for v in z], "im" => [imag(v) for v in z])

"Family convention of the TUST comparison for the problem's ux0 mode (see postprocess.jl header)."
function family_convention(prob::Problem)
    mode = prob.loading.incident.ux0_mode
    d = Dict{String,Any}("c" => "Re(amplitude)", "s" => "-Im(amplitude)", "time_factor" => "exp(-i omega t)")
    if mode == "tust_drained"
        d["normal_stress_terms"] = "s"; d["shear_stress_terms"] = "c"
    elseif mode == "tust_undrained"
        d["normal_stress_terms"] = "c"; d["shear_stress_terms"] = "s"
    end
    d["ux0_mode"] = mode
    d
end

"Byte-level provenance of the loaded package tree, cached per solution."
function source_provenance(sol::Solution)
    get!(sol.cache, :source_provenance) do
        root = normpath(joinpath(@__DIR__, "..", ".."))
        paths = String[]
        for (dir, _, files) in walkdir(joinpath(root,"src")), file in files
            endswith(file,".jl") && push!(paths,joinpath(dir,file))
        end
        for file in ("Project.toml","Manifest.toml")
            isfile(joinpath(root,file)) && push!(paths,joinpath(root,file))
        end
        hashes = Dict(relpath(p,root)=>bytes2hex(sha256(read(p))) for p in sort(paths))
        Dict("package_version"=>string(Base.pkgversion(@__MODULE__)), "files_sha256"=>hashes,
             "scope"=>"Loaded package source tree and dependency files; run this package from immutable inputs")
    end
end

"Common header of the output files."
function output_header(sol::Solution)
    soil = soil_material(sol.problem)
    Dict{String,Any}("schema" => "porowave-output/1", "source_provenance"=>source_provenance(sol), "created" => Dates.format(Dates.now(), "yyyy-mm-ddTHH:MM:SS"),
                     "omega" => sol.omega, "f_Hz" => sol.omega / 2pi, "k" => cplx_out(sol.inc.k), "wavelength" => 2pi / real(sol.inc.k),
                     "G" => soil.G, "AkG" => real(sol.inc.k) * soil.G, "normalization_note" => "AkG assumes TUST A=1m; for explicit ux0 this is only kG, not an amplitude-normalized demand", "R" => tunnel_R(sol.problem), "h" => tunnel_h(sol.problem),
                     "ux0" => cplx_out(ux0_or(sol.inc)), "families" => family_convention(sol.problem))
end

"wall.json content: complex wall amplitudes on the ordered wall nodes plus the diametral change."
function wall_dict(sol::Solution; recovered::Bool=true)
    wf = wall(sol; recovered=recovered)
    wf === nothing && return nothing
    d = output_header(sol)
    d["description"] = "Soil-side fields on the cavity wall nodes (complex amplitudes, SI); stt = total hoop stress, stt_eff = Biot effective, stt_terz = stt + p, dd = u_r(theta) + u_r(theta + pi); normalise stresses by AkG and dd by k R for the TUST families"
    d["pressure_definition"] = "Total complex pore pressure at the soil-side wall; not incident-subtracted induced pressure"
    d["pressure_operator"] = sol.problem.solver.q8 ? "Constitutive element-edge derivative recovery; not qualified by the Q1-projected shallow comparison" : (sol.mats[1] isa Biot && haspdofs(sol.mats[1]) ? "Native continuous Q1 pressure on the mixed-element wall" : "Pressure-free model: p=0 and no independent pressure equation")
    d["flow_scope"] = "Recovered W is a visualization/field recovery; it is not the conservative branch discharge or a local mass-balance certificate"
    d["theta"] = wf.theta
    for q in (:ur, :ut, :wr_minus_ur, :wr_rec_minus_ur, :p, :srr, :stt, :srt, :stt_eff, :stt_terz, :ux, :uy)
        d[string(q)] = cvec(getfield(wf, q))
    end
    d["dd"] = cvec(diametral(wf.ur))
    d["recovered_flow"] = recovered && gradp(sol) !== nothing
    d
end

"liner.json content: thrust N, moment M, shear V at the nodal angles."
function liner_dict(sol::Solution)
    lf = liner(sol)
    lf === nothing && return nothing
    d = output_header(sol)
    d["description"] = "Liner resultants per unit length (complex amplitudes, SI): N thrust (tension +), M moment (tension on the outer fibre +), V shear; normalise N, V by AkG R and M by AkG R^2"
    d["theta"] = lf.theta; d["rm"] = lf.rm
    for q in (:N, :M, :V)
        d[string(q)] = cvec(getfield(lf, q))
    end
    d
end

"points.json content."
function points_dict(sol::Solution, points; total::Bool=true)
    fs = fields_at(sol, points; total=total)
    d = output_header(sol)
    d["description"] = "Fields at the requested points (complex amplitudes); null outside the mesh. DRM layer and PML points are computational fields, not physical stress/pressure observations"
    d["points"] = [f === nothing ? nothing :
                   Dict{String,Any}("x" => f.x, "y" => f.y, "U" => cvec(f.U), "W" => cvec(f.W), "p" => cplx_out(f.p),
                                    "stress" => cvec(collect(f.st)), "stress_eff" => cvec(collect(f.s2)), "region" => string(f.region),
                                    "element" => f.element, "total" => f.total) for f in fs]
    d
end

"summary.json content: sizes, timings, frequency and regime numbers."
function summary_dict(sol::Solution)
    rep = mesh_report(sol.mesh)
    d = output_header(sol)
    d["dofs"] = Dict("raw" => sol.dm.n, "reduced" => sol.raw.ndof)
    d["mesh"] = Dict("nodes" => rep.nodes, "elements" => rep.elements, "hmin" => rep.hmin, "hmax" => rep.hmax,
                     "min_jacobian_ratio" => rep.min_jacobian_ratio, "max_aspect" => rep.max_aspect,
                     "regions" => Dict(string(r) => c for (r, c) in rep.counts), "q8" => size(sol.mesh.E, 1) == 8)
    d["timings_s"] = Dict(string(k) => v for (k, v) in pairs(sol.timings))
    d["threads"] = Threads.nthreads()
    d["julia"] = string(VERSION)
    d["pml"] = Dict("x0" => sol.pml.x0, "y0" => sol.pml.y0, "L" => sol.pml.Lx, "beta" => cplx_out(sol.pml.beta), "m" => sol.pml.m, "ratio" => sol.pml.ratio)
    d["rayleigh_residual"] = sol.inc.residual
    d["lined"] = is_lined(sol.problem); d["interface"] = string(interface_type(sol.problem))
    d["resolved_interface"] = string(sol.raw.interface)
    d["linear_solve"] = Dict(string(k) => v for (k, v) in pairs(sol.raw.linear_solve))
    d["outer_condition"] = "Zero scattered U and W on the outer PML edge wherever those DOFs exist; pressure is not independently prescribed"
    d["resolved_hydraulics"] = sol.raw.resolved_hydraulics
    d["hydraulic"] = Dict("surface" => string(hydraulic_bc(sol.problem, "surface")), "wall" => string(hydraulic_bc(sol.problem, "wall")),
                          "incident" => string(sol.problem.loading.incident.hydraulic))
    d["materials"] = Dict(n => material_summary(n, m) for (n, m) in sol.problem.materials)
    rg = regime(sol)
    rg === nothing || (d["regime"] = Dict(string(k) => v for (k, v) in pairs(rg)))
    wf = wall(sol; recovered=false)
    if wf !== nothing
        AkG = d["AkG"]
        d["wall_peaks"] = Dict("stt_over_AkG" => maximum(abs.(wf.stt)) / AkG, "stt_eff_over_AkG" => maximum(abs.(wf.stt_eff)) / AkG,
                               "p_over_AkG" => maximum(abs.(wf.p)) / AkG, "dd_over_kR" => maximum(abs.(diametral(wf.ur))) / (real(sol.inc.k) * tunnel_R(sol.problem)))
    end
    lf = liner(sol)
    if lf !== nothing
        AkG = d["AkG"]; R = tunnel_R(sol.problem)
        d["liner_peaks"] = Dict("N_over_AkGR" => maximum(abs.(lf.N)) / (AkG * R), "M_over_AkGR2" => maximum(abs.(lf.M)) / (AkG * R^2),
                                "V_over_AkGR" => maximum(abs.(lf.V)) / (AkG * R))
    end
    d
end

"JSON serialisation with non-finite numbers written as strings."
json_sanitize(x::AbstractFloat) = isfinite(x) ? x : string(x)
json_sanitize(x::Complex) = [json_sanitize(real(x)), json_sanitize(imag(x))]
json_sanitize(x::AbstractDict) = Dict{String,Any}(string(k) => json_sanitize(v) for (k, v) in x)
json_sanitize(x::NamedTuple) = Dict{String,Any}(string(k) => json_sanitize(v) for (k, v) in pairs(x))
json_sanitize(x::AbstractVector) = Any[json_sanitize(v) for v in x]
json_sanitize(x::Tuple) = Any[json_sanitize(v) for v in x]
json_sanitize(x::Symbol) = string(x)
json_sanitize(x) = x
write_json(path::AbstractString, d) = open(io -> JSON3.pretty(io, JSON3.write(json_sanitize(d))), path, "w")

"Complex vector back from a {\"re\", \"im\"} dictionary (as written by wall_dict / liner_dict)."
read_cvec(d) = ComplexF64.(Float64.(d["re"]), Float64.(d["im"]))
