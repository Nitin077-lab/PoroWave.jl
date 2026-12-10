# High-level drivers: tunnel (unlined / lined) in a half-space under an incident Rayleigh wave.

"TUST A-normalization of the incident wave (see postprocess.jl header): returns ux0 for A = 1."
function tust_ux0(mode::Symbol, nu)
    mode in (:drained, :undrained) || throw(ArgumentError("Unknown TUST normalization mode: $mode"))
    if mode === :drained
        beta = (1 - 2nu) / (2(1 - nu))
    else
        beta = 0.0
    end
    f(q) = (2 - q^2)^2 - 4 * sqrt(1 - beta * q^2) * sqrt(1 - q^2)
    lo, hi = 0.05, 1 - 1e-12
    for _ in 1:200
        mid = (lo + hi) / 2
        f(mid) > 0 ? (hi = mid) : (lo = mid)
    end
    q = (lo + hi) / 2
    b = sqrt(1 - q^2)
    mode === :drained ? complex(q^2 / 2) : -im * (2 - q^2 - 2b) / 2, q
end

"Underlying Biot/elastic material of a driver soil (the equal-order `UWQ8` wrapper is unwrapped)."
incident_base_material(m::UWQ8) = m.b
incident_base_material(m) = m

"Field-wise equality of two material descriptions (same type and equal coefficients/inertia model)."
same_material(a, b) = typeof(a) === typeof(b) && all(getfield(a, f) == getfield(b, f) for f in fieldnames(typeof(a)))

"""
    check_incident_compatibility(inc, soil, omega; surface=nothing)

Contract between an incident-field provider `inc` and the DRM drivers (`run_tunnel`, `run_geometry`):

1. `inc.omega` must exist and equal the model angular frequency `omega` (relative tolerance 8 eps);
2. when `inc` exposes `medium` (all built-in providers: `rayleigh`, `plane_body`, `vertical_body`,
   `oblique_body`), it must be the model soil, compared field by field after unwrapping `UWQ8`:
   moduli, porosity, densities, Biot coefficient, saturation (invM), conductivity kD, tortuosity and
   the inertia model (`:full` / `:up`);
3. `surface` is the modelled free-surface hydraulic condition when it is relevant (poroelastic soil
   with pressure unknowns and a surface set), else `nothing`. When it is `:sealed` or `:drained` and the
   incident declares a free-surface condition (`inc.hydraulic` in `:sealed`/`:drained`), they must agree.

A custom provider without `medium` is accepted on frequency alone; its material and surface consistency
are then the caller's responsibility. A small linear-solve backward error does not detect an
inconsistent incident field. Throws `ArgumentError` on violation; returns `nothing`.
"""
function check_incident_compatibility(inc, soil, omega; surface=nothing)
    hasproperty(inc, :omega) || throw(ArgumentError("Incident provider must expose its angular frequency `omega`"))
    wi = inc.omega
    wi isa Real && isfinite(wi) && abs(wi - omega) <= eps(Float64(omega)) * 8 ||
        throw(ArgumentError("Incident/model frequencies differ: incident omega = $wi, model omega = $omega"))
    if hasproperty(inc, :medium) && inc.medium !== nothing
        same_material(incident_base_material(inc.medium), incident_base_material(soil)) ||
            throw(ArgumentError("Incident field was built for a different soil (material coefficients or inertia model differ); rebuild it with the model soil"))
    end
    if surface in (:sealed, :drained) && hasproperty(inc, :hydraulic) && inc.hydraulic in (:sealed, :drained)
        inc.hydraulic === surface ||
            throw(ArgumentError("Incident surface hydraulics ($(inc.hydraulic)) differ from the modelled surface condition ($surface)"))
    end
    nothing
end

"""
    run_tunnel(; soil, liner=nothing, omega, inc, hyd_surface=:sealed, hyd_wall=:sealed,
                 meshkw, pml, ps=soil.G, verbose=true, max_backward_error=1e-9)

Builds the mesh (`tunnel_mesh(; meshkw...)`), assembles K - w^2 M - i w C with PML, applies the DRM forces
of the incident wave `inc` (PlaneWave of the same soil), solves, and returns solution and wall fields.

Safeguards: `inc` must satisfy `check_incident_compatibility` (frequency, soil identity, surface hydraulics).
For a supplied `mesh` the interface topology is fixed by `mesh.info[:slip]`; the requested `interface` must
agree with it (`ArgumentError` otherwise). `interface = :spring` uses the slip topology with a zero-thickness
interface of normal and tangential stiffness `interface_stiffness = (k_n, k_s)` [Pa/m] instead of the slip
constraint (`interface_spring_matrix`); k_n = Inf keeps the slip normal tie and adds only the tangential spring. The resolved interface (`:bonded`, `:slip`, `:spring`, or `:none` when
unlined) is returned as `interface`. The final linear
solution is accepted by `solve_constrained` (finite values, componentwise backward error <= `max_backward_error`);
the measured values are returned in `linear_solve`. `refine` = maximum accepted iterative-refinement steps (default 1;
each step is kept only if it lowers the backward error). `reduced_unknowns = :relative` factorises with w = W - U as
unknown where possible (see `solve_constrained`); use it at very low hydraulic conductivity. Default `:absolute`.
`reduced_unknowns = :relative_assembled` forms the element matrices and the wave input directly in U, w = W - U and p
(`assemble_relative`), so that the drag is never added to the stiffness; the result then also carries `x_relative`
(the solution in U, w, p), the accurate source of the relative flow. Use it for clay-like conductivity.
`assembly = :planned` builds an `AssemblyPlan` and assembles without per-element allocation (bitwise identical
matrix); passing a prebuilt `AssemblyPlan` (e.g. from a `solve=false` call on the same mesh) reuses it across
frequencies and loads. Default `:original` keeps the triplet assembly.
`checks = :report | :warn | :error` runs `check_model` (mesh per wavelength, drainage layer, boundary zone) before the
solve and returns its report as `model_check`; `:error` refuses an under-resolved model. Default `:off`.
`max_forward_error = tol` estimates the forward error of the linear solution for the solid and fluid displacements, the
pore pressure and the relative flow (`linear_solve.forward_error`). Above `tol` the system is solved again with the
relative flow as unknown, first in the factorisation (`:relative`), then in the assembly (`:relative_assembled`), and
an error is raised if the estimate is still above `tol`. `Inf` only estimates.
Default `nothing`: no estimate.
"""
function run_tunnel(; soil, liner=nothing, omega, inc, hyd_surface=:sealed, hyd_wall=:sealed, meshkw=nothing,
                    pml, ps=soilbiot_G(soil), nq=3, verbose=true, mesh=nothing, interface=:bonded, q8=false,
                    extra_mats=Any[], setup! =nothing, wall_constraint=:nodal, solve=true, backend=:umfpack, diagnostics=nothing,
                    wall_leakance=nothing, max_backward_error::Real=DEFAULT_MAX_BACKWARD_ERROR, interface_stiffness=nothing, refine::Int=1,
                    reduced_unknowns::Symbol=:absolute, assembly=:original, checks::Symbol=:off,
                    max_forward_error=nothing)
    interface in (:bonded, :slip, :spring) || throw(ArgumentError("Unknown interface: $interface"))
    assembly in (:original, :planned) || assembly isa AssemblyPlan ||
        throw(ArgumentError("assembly must be :original, :planned or an AssemblyPlan"))
    reduced_unknowns in (:absolute, :relative, :relative_assembled) ||
        throw(ArgumentError("reduced_unknowns must be :absolute, :relative or :relative_assembled"))
    reduced_unknowns === :relative_assembled && assembly !== :original &&
        throw(ArgumentError("reduced_unknowns = :relative_assembled has its own assembly; keep assembly = :original"))
    max_forward_error === nothing || (max_forward_error isa Real && max_forward_error > 0) ||
        throw(ArgumentError("max_forward_error must be nothing or a positive real (Inf: estimate only)"))
    checks in (:off, :report, :warn, :error) || throw(ArgumentError("checks must be :off, :report, :warn or :error"))
    interface === :spring ? check_interface_stiffness(interface_stiffness) :
        interface_stiffness === nothing || throw(ArgumentError("interface_stiffness applies only to interface = :spring"))
    hyd_surface in (:sealed, :drained) || throw(ArgumentError("Unknown surface hydraulics: $hyd_surface"))
    hyd_wall in (:sealed, :drained, :leaky) || throw(ArgumentError("Unknown wall hydraulics: $hyd_wall"))
    # Opt-in leaky (Robin) wall: leakance k_l/t_l [1/s] required; absent otherwise (defaults unchanged).
    hyd_wall === :leaky ? check_leakance(wall_leakance) :
        wall_leakance === nothing || throw(ArgumentError("wall_leakance applies only to hyd_wall = :leaky"))
    hyd_wall === :leaky && wall_constraint !== :nodal && throw(ArgumentError("Leaky wall uses no wall constraint; keep wall_constraint = :nodal"))
    wall_constraint in (:nodal, :weak) || throw(ArgumentError("Unknown wall constraint: $wall_constraint"))
    isfinite(omega) && omega > 0 || throw(ArgumentError("Dynamic frequency must be finite and positive"))
    isfinite(ps) && ps > 0 || throw(ArgumentError("Pressure scaling must be finite and positive"))
    check_max_backward_error(max_backward_error)
    poro = isbiot(soil) && (soil isa UWQ8 || !pressure_free(soil))
    check_incident_compatibility(inc, soil, omega; surface=poro ? hyd_surface : nothing)
    t0 = time()
    if mesh === nothing
        mesh = tunnel_mesh(; slip=(interface in (:slip, :spring)), meshkw...)
    else
        # A supplied mesh fixes the topology: slip pairs exist only if it was built with them.
        supplied = get(mesh.info, :slip, false) ? :slip : :bonded
        supplied === (interface === :spring ? :slip : interface) || throw(ArgumentError("Requested interface = :$interface, but the supplied mesh has $supplied topology (mesh.info[:slip] = $(get(mesh.info, :slip, false))); build the mesh with the matching topology"))
    end
    resolved_interface = liner === nothing ? :none : interface === :spring ? :spring : get(mesh.info, :slip, false) ? :slip : :bonded
    q8 && (mesh = q8mesh(mesh))
    mats = liner === nothing ? Any[soil] : Any[soil, liner]
    liner === nothing && !isempty(extra_mats) && push!(mats, nothing)
    append!(mats, extra_mats)
    setup! === nothing || setup!(mesh, mats)       # e.g. absorbing-layer material assignment
    # Opt-in checks of the mesh and the boundary zone before anything is assembled (default :off, results unchanged).
    model_check = checks === :off ? nothing :
        check_model(mesh, mats, omega; pml, hydraulics=Dict(:wall => hyd_wall, :surface => hyd_surface), action=checks)
    dm = build_dofs(mesh, mats)
    c = Constraints()
    for k in mesh.sets[:outer]
        fixnode!(c, dm, k)
    end
    if liner !== nothing && get(mesh.info, :slip, false) && (interface !== :spring || rigid_normal(interface_stiffness))
        R = mesh.info[:R]; yc = mesh.info[:yc]
        for (kl, ks) in zip(mesh.sets[:liner_outer], mesh.sets[:wall])
            th = atan(mesh.X[2, ks] - yc, mesh.X[1, ks])
            slip!(c, kl, ks, cos(th), sin(th))
        end
    end
    # M=0 mixed formulation has no pressure equation and applies no U/W seal.
    # Preserve this established limit, but expose it rather than silently calling it sealed.
    resolved_hydraulics = (; requested_surface=hyd_surface, requested_wall=hyd_wall,
        applied_surface=poro ? hyd_surface : :pressure_free,
        applied_wall=poro ? hyd_wall : :pressure_free,
        relative_normal_constraint=poro && (hyd_surface === :sealed || hyd_wall === :sealed))
    hyd_wall === :leaky && !(poro && soil isa Biot) && throw(ArgumentError("Leaky wall needs a Biot soil with finite M (Q9/Q1 path)"))
    if !poro && isbiot(soil) && (hyd_surface === :sealed || hyd_wall === :sealed)
        @warn "M=0 mixed model is pressure-free: requested seals are not applied" resolved_hydraulics
    end
    if poro
        for k in mesh.sets[:surface]
            hyd_surface === :sealed ? seal!(c, k, 0.0, 1.0) : fix!(c, dm.P[k])
        end
        R = mesh.info[:R]; yc = mesh.info[:yc]
        if hyd_wall === :sealed && wall_constraint === :weak
            weak_sealed_wall!(c, mesh, dm)
        else
            for k in mesh.sets[:wall]
                hyd_wall === :leaky && break     # Robin term enters the matrix; no wall constraint
                th = atan(mesh.X[2, k] - yc, mesh.X[1, k])
                hyd_wall === :sealed ? seal!(c, k, cos(th), sin(th)) : fix!(c, dm.P[k])
            end
        end
    end
    t1 = time()
    T, g = transformation(dm, c)
    f, inint = drm_force(mesh, dm, mats, omega, inc; ps=ps, nq=nq)
    solve || return (; mesh, dm, mats, T, g, f, inint, ps, constraints=c, resolved_hydraulics, interface=resolved_interface, model_check)
    pairs = relative_pairs(dm)
    extras() = begin        # boundary and interface terms outside the element loop (absolute unknowns)
        B = spzeros(ComplexF64, dm.n, dm.n)
        poro && hyd_wall === :leaky && (B += leaky_wall_matrix(mesh, dm, mats, omega, :wall, wall_leakance))
        resolved_interface === :spring && (B += interface_spring_part(mesh, dm, interface_stiffness))
        B
    end
    A = nothing
    if reduced_unknowns !== :relative_assembled
        plan = assembly === :original ? nothing : assembly === :planned ? AssemblyPlan(mesh, dm, mats) : assembly
        A = assemble(mesh, dm, mats, omega; pml=pml, ps=ps, nq=nq, plan=plan)
        poro && hyd_wall === :leaky && (A += leaky_wall_matrix(mesh, dm, mats, omega, :wall, wall_leakance))
        resolved_interface === :spring && (A += interface_spring_part(mesh, dm, interface_stiffness))
    end
    t2 = time()
    sdiag = diagnostics === nothing ? Dict{String,Any}() : diagnostics
    certify = max_forward_error === nothing ? nothing : (; classes=dof_classes(dm), pairs)
    symmetry = relative_inertia(soil) ? :symmetric : :general
    # One strategy = one way of writing the same equations for the linear solver.
    function solve_with(strategy)
        if strategy === :relative_assembled
            Arel = assemble_relative(mesh, dm, mats, omega; pml=pml, ps=ps, nq=nq)
            B = extras()
            if nnz(B) > 0
                Qr = I + relative_shift(dm.n, pairs)
                Arel += sparse(transpose(Qr)) * B * Qr
            end
            frel, _ = drm_force_relative(mesh, dm, mats, omega, inc; ps=ps, nq=nq)
            return solve_relative_assembled(Arel, frel, T, g, pairs; backend, diagnostics=sdiag, refine, matrix_symmetry=symmetry,
                                            max_backward_error, certify)
        end
        xs, ns = solve_constrained(A, f, T, g;backend,diagnostics=sdiag,refine,matrix_symmetry=symmetry,max_backward_error,
                                   relative_pairs=strategy === :relative ? pairs : nothing, certify)
        (xs, ns, nothing)
    end
    x, nred, x_relative = solve_with(reduced_unknowns)
    if certify !== nothing
        sdiag["forward_error_limit"] = Float64(max_forward_error); sdiag["solve_strategy"] = string(reduced_unknowns)
        # Automatic fallback: the same equations with the relative flow as unknown, first in the factorisation of the
        # assembled matrix, then in the element matrices themselves.
        chain = isempty(pairs) ? Symbol[] : reduced_unknowns === :absolute ? [:relative, :relative_assembled] :
                reduced_unknowns === :relative ? [:relative_assembled] : Symbol[]
        tried = Any[string(reduced_unknowns) => sdiag["forward_error"]]
        for strategy in chain
            sdiag["forward_error_max"] <= max_forward_error && break
            A === nothing && strategy !== :relative_assembled && continue
            x, nred, x_relative = solve_with(strategy)
            push!(tried, string(strategy) => sdiag["forward_error"])
            sdiag["solve_strategy"] = string(strategy) * " (automatic, after " * join(first.(tried[1:end-1]), ", ") * ")"
        end
        length(tried) > 1 && (sdiag["forward_error_absolute"] = tried[1].second; sdiag["forward_error_tried"] = tried)
        sdiag["forward_error_max"] <= max_forward_error || throw(LinearSolveAcceptanceError(
            "estimated forward error " * string(sdiag["forward_error_max"]) * " exceeds the limit " * string(max_forward_error) *
            " (keyword max_forward_error); groups: " * string(sdiag["forward_error"]), sdiag))
    end
    linear_solve = linear_solve_record(sdiag)
    t3 = time()
    wf = isempty(mesh.sets[:wall]) ? nothing : wall_fields(mesh, dm, mats, x; ps=ps)
    lf = liner === nothing ? nothing : liner_forces(mesh, dm, mats, x)
    verbose && @printf("  mesh %d el, %d nodes, %d dofs (reduced %d); setup %.1fs assemble %.1fs solve %.1fs\n",
        size(mesh.E, 2), size(mesh.X, 2), dm.n, nred, t1 - t0, t2 - t1, t3 - t2)
    (; mesh, dm, mats, x, wall=wf, liner=lf, inint, ndof=nred, times=(setup=t1 - t0, assemble=t2 - t1, solve=t3 - t2), ps,
       T, g, f, constraints=c, resolved_hydraulics, interface=resolved_interface, linear_solve, model_check, x_relative)
end

"Final-solve acceptance record (algebraic only) extracted from `solve_constrained` diagnostics."
function linear_solve_record(d)
    rec = (; backward_error=d["backward_error"], initial_backward_error=get(d, "initial_backward_error", d["backward_error"]),
        backward_error_limit=d["backward_error_limit"], accepted_steps=d["accepted_steps"], solution_finite=d["solution_finite"],
        scope="Componentwise backward error of the reduced linear system; not a physical-accuracy bound")
    haskey(d, "forward_error") || return rec
    (; rec..., forward_error=d["forward_error"], forward_error_max=d["forward_error_max"], forward_error_limit=d["forward_error_limit"],
       solve_strategy=d["solve_strategy"], forward_error_absolute=get(d, "forward_error_absolute", nothing),
       forward_error_scope="Estimated componentwise bound of the relative error of each group of unknowns of the linear system; discretisation error is separate")
end
soilbiot_G(m) = m isa UWQ8 ? m.b.G : m.G

"Scattered (exterior) / total (interior) nodal field check for free-field runs: returns max ratios."
function freefield_errors(res, inc)
    mesh, dm, x = res.mesh, res.dm, res.x
    umax_inc = 0.0; e_int = 0.0; e_ext = 0.0; p_int = 0.0; pmax = 0.0
    for k in 1:size(mesh.X, 2)
        any(mesh.region[e] === :pml for e in []) && continue
        X, Y = mesh.X[1, k], mesh.X[2, k]
        (abs(X) > mesh.info[:Lx] || Y < -mesh.info[:Ly]) && continue   # skip PML nodes
        f = field(inc, X, Y)
        u = [x[dm.U[1, k]], x[dm.U[2, k]]]
        umax_inc = max(umax_inc, norm(f.U))
        if res.inint[k]
            e_int = max(e_int, norm(u - f.U))
            if dm.P[k] > 0
                p_int = max(p_int, abs(x[dm.P[k]] * res.ps - f.p)); pmax = max(pmax, abs(f.p))
            end
        else
            e_ext = max(e_ext, norm(u))
        end
    end
    (; interior_rel=e_int / umax_inc, exterior_rel=e_ext / umax_inc, p_interior_rel=pmax > 0 ? p_int / pmax : 0.0, umax_inc)
end

"Consistent load of a prescribed traction t(x,y) (2-vector, function) on the xi = -1 edge of the soil
elements adjacent to the wall node set (Gauss on the curved isoparametric edge)."
function wall_traction_load!(f, mesh::Mesh, dm::DofMap, tfun; set=:wall, ngp=5)
    pos = Set(mesh.sets[set])
    xg, wg = gauss1d(ngp)
    for e in axes(mesh.E, 2)
        mesh.mat[e] == 1 || continue
        nodes = mesh.E[:, e]
        (nodes[1] in pos && nodes[8] in pos && nodes[4] in pos) || continue
        Xe = mesh.X[:, nodes]
        for (eta, w) in zip(xg, wg)
            N, dN = shape_q9(-1.0, eta)
            x = sum(N[k] * Xe[1, k] for k in 1:9); y = sum(N[k] * Xe[2, k] for k in 1:9)
            ds = hypot(sum(dN[2, k] * Xe[1, k] for k in 1:9), sum(dN[2, k] * Xe[2, k] for k in 1:9)) * w
            t = tfun(x, y)
            for k in 1:9
                f[dm.U[1, nodes[k]]] += N[k] * t[1] * ds
                f[dm.U[2, nodes[k]]] += N[k] * t[2] * ds
            end
        end
    end
    f
end

"Quasi-static Problem II with the same elements (elastic soil): K u^c = traction load (-s^I n on the wall),
u^c = 0 on the outer boundary (no PML). Returns total wall fields (incident + correction)."
function run_static_correction(; soil::Elastic, inc, meshkw, mesh=nothing)
    mesh === nothing && (mesh = tunnel_mesh(; meshkw...))
    mats = Any[soil]
    dm = build_dofs(mesh, mats)
    c = Constraints()
    for k in mesh.sets[:outer]; fixnode!(c, dm, k); end
    A = assemble(mesh, dm, mats, 0.0)
    yc = mesh.info[:yc]
    f = zeros(ComplexF64, dm.n)
    wall_traction_load!(f, mesh, dm, (x, y) -> begin
        fi = field(inc, x, y); r = hypot(x, y - yc); er = (x / r, (y - yc) / r)
        # soil outward normal is -e_r ; load = -s^I n_out = s^I e_r
        (fi.st[1] * er[1] + fi.st[3] * er[2], fi.st[3] * er[1] + fi.st[2] * er[2])
    end)
    T, g = transformation(dm, c)
    xc, _ = solve_constrained(A, f, T, g)
    # total = incident nodal + correction
    x = copy(xc)
    for k in 1:size(mesh.X, 2)
        fi = field(inc, mesh.X[1, k], mesh.X[2, k])
        x[dm.U[1, k]] += fi.U[1]; x[dm.U[2, k]] += fi.U[2]
    end
    (; mesh, dm, x, wall=wall_fields(mesh, dm, mats, x))
end

"""
    run_static_correction_lined(; soil::Elastic, liner::Elastic, inc, meshkw, interface=:bonded,
                                  interface_stiffness=nothing, mesh=nothing)

Quasi-static lined opening with the same elements: the soil carries incident + correction, u = u^I + u^c, and the
liner u^l = u^I + v. Weak form with u^c = 0 on the outer boundary (no PML):
  K_soil u^c + K_liner v = int_wall s^I e_r . w ds - K_liner u^I,
the wall load of the unlined correction plus the liner stiffness acting on the incident field. Because u^I is
continuous across the wall, the interface conditions on (u^c, v) are the homogeneous ones of the chosen interface
(bonded: shared nodes; :slip: normal tie; :spring: `interface_spring_matrix`). Liner inertia is neglected.
Returns total wall fields and liner forces.
"""
function run_static_correction_lined(; soil::Elastic, liner::Elastic, inc, meshkw, interface=:bonded,
                                      interface_stiffness=nothing, mesh=nothing)
    interface in (:bonded, :slip, :spring) || throw(ArgumentError("Unknown interface: $interface"))
    interface === :spring ? check_interface_stiffness(interface_stiffness) :
        interface_stiffness === nothing || throw(ArgumentError("interface_stiffness applies only to interface = :spring"))
    mesh === nothing && (mesh = tunnel_mesh(; slip=(interface in (:slip, :spring)), meshkw...))
    mats = Any[soil, liner]
    dm = build_dofs(mesh, mats)
    c = Constraints()
    for k in mesh.sets[:outer]; fixnode!(c, dm, k); end
    yc = mesh.info[:yc]
    if interface === :slip || (interface === :spring && rigid_normal(interface_stiffness))
        for (kl, ks) in zip(mesh.sets[:liner_outer], mesh.sets[:wall])
            th = atan(mesh.X[2, ks] - yc, mesh.X[1, ks]); slip!(c, kl, ks, cos(th), sin(th))
        end
    end
    A = assemble(mesh, dm, mats, 0.0)
    interface === :spring && (A += interface_spring_part(mesh, dm, interface_stiffness))
    f = zeros(ComplexF64, dm.n)
    wall_traction_load!(f, mesh, dm, (x, y) -> begin
        fi = field(inc, x, y); r = hypot(x, y - yc); er = (x / r, (y - yc) / r)
        (fi.st[1] * er[1] + fi.st[3] * er[2], fi.st[3] * er[1] + fi.st[2] * er[2])
    end)
    uI = zeros(ComplexF64, dm.n)
    for k in 1:size(mesh.X, 2)
        fi = field(inc, mesh.X[1, k], mesh.X[2, k]); uI[dm.U[1, k]] = fi.U[1]; uI[dm.U[2, k]] = fi.U[2]
    end
    for e in axes(mesh.E, 2)
        mesh.mat[e] == 2 || continue
        nodes = view(mesh.E, :, e)
        Ke = element_matrix(mesh.X[:, nodes], liner, 0.0)
        d = elemdofs(dm, nodes, liner)
        f[d] .-= Ke * uI[d]
    end
    T, g = transformation(dm, c)
    xc, _ = solve_constrained(A, f, T, g)
    x = xc .+ uI
    (; mesh, dm, x, mats, wall=wall_fields(mesh, dm, mats, x), liner=liner_forces(mesh, dm, mats, x), interface)
end
