# Earthquake (transient) response by frequency superposition of the frequency-domain model, its time-domain (HHT)
# check, and the equivalent-linear 2-D tunnel model driven by the strain-compatible column free field.
#
# Frequency model (FDModel): an opening_mesh (one lined/unlined opening, or none = free field), the constraints of
# run_geometry, per-element assembly materials (homogeneous soil, or the layered column materials outside the DRM
# interior and strain-compatible materials inside), a modal PML designed per frequency (design_body_pml of the
# declared PML material, reach 0, fixed mesh) and the DRM forces of an incident provider (vertical_body: exact
# homogeneous half-space; ColumnField: layered column). One solve per frequency gives the complex amplitudes of the
# observed quantities per unit incident (vertical_body) or control (column) amplitude.

struct FDModel
    mesh::Mesh                 # observation mesh (mat 1 soil, 2 liner)
    meq::Mesh                  # assembly mesh (material id per element)
    dm::DofMap
    T::SparseMatrixCSC{Float64,Int}
    g::Vector{ComplexF64}
    ps::Float64
    mats::Vector{Any}          # observation materials [soil, liner]
    emats::Vector{Any}         # assembly materials (meq.mat indexes this)
    pmlmat::Biot
    inint::BitVector           # total-field nodes
    soil_int::Vector{Int}      # interior soil elements (strain operator rows 3i-2:3i)
    Sop::SparseMatrixCSC{Float64,Int}
    surf::Vector{Int}          # observed surface nodes
    pts::Vector{Int}           # observed nodes (points)
    liner::Bool
end

"opening_mesh keywords of the shallow circular tunnel (or the free-field box when R = 0)."
function eq_mesh_kwargs(; R=2.0, H=4.0, tl=0.05R, Nth=128, Nl=4, hmax=0.6, dr_wall=R / 200, growth=1.2, Ls=1.3R,
                        a=4R, d=6R, Lx=8R, Ly=10R, Lpml=8R, Npml=32, hydraulics=Dict(:wall => :sealed, :surface => :sealed),
                        yrows=Float64[], slip::Bool=false)
    # slip = true: full-slip liner interface (coincident soil and liner wall nodes tied in the normal direction;
    # the slip topology of opening_mesh / run_geometry, as in the shapes study). Default: no-slip (bonded).
    openings = R > 0 ? [(; R, center=(0.0, -H), tl, Nth, Nl, Ls, dr_wall, growth, slip, radial_refinement=:auto)] : []
    kw = (; openings, halfspace=true, a, d, top=a, Lx, Ly, Lpml, Npml, hmax, hydraulics)
    # optional prescribed rows (e.g. from wavelength_rows); lines inside the opening patch are kept by the patch itself
    isempty(yrows) && return kw
    ex = R > 0 ? [y for y in yrows if !(-H - Ls < y < -H + Ls)] : collect(Float64, yrows)
    (; kw..., ylines_extra=Float64[y for y in ex if -Ly < y < 0])
end

"Centre-point strain operator (exx, eyy, gxy per element) of the given soil elements."
function strain_operator(mesh::Mesh, dm::DofMap, elems)
    I_ = Int[]; J_ = Int[]; V_ = Float64[]
    for (i, e) in enumerate(elems)
        nodes = mesh.E[:, e]; Xe = mesh.X[:, nodes]
        _, dN = shape(autoshp(Xe), 0.0, 0.0)
        _, dNdx = jacobian(Xe, dN)
        for (k, nd) in enumerate(nodes)
            ux = dm.U[1, nd]; uy = dm.U[2, nd]
            push!(I_, 3i - 2); push!(J_, ux); push!(V_, dNdx[1, k])
            push!(I_, 3i - 1); push!(J_, uy); push!(V_, dNdx[2, k])
            push!(I_, 3i); push!(J_, ux); push!(V_, dNdx[2, k])
            push!(I_, 3i); push!(J_, uy); push!(V_, dNdx[1, k])
        end
    end
    sparse(I_, J_, V_, 3length(elems), dm.n)
end

"Distance of the element centroid from the DRM boundary (sides x = +-a and base y = -d; the ground surface is not a DRM boundary)."
function drm_distance(md::FDModel, e)
    xc, yc = centroid(md.mesh, e)
    min(md.mesh.info[:a] - abs(xc), yc + md.mesh.info[:d])
end

nearest_node(mesh, x, y; nodes=axes(mesh.X, 2)) = nodes[argmin([hypot(mesh.X[1, k] - x, mesh.X[2, k] - y) for k in nodes])]

"""
    fd_model(; soil, liner=nothing, meshkw, hydraulics, surface_x=Float64[], points=[], pmlmat=soil, interface_stiffness=nothing)

Mesh (opening_mesh(; meshkw...)), constraints and DRM partition of run_geometry, observation nodes (surface nodes
nearest to `surface_x`, nodes nearest to `points`) and the interior-soil strain operator. Assembly materials are the
homogeneous [soil, liner]; `set_layered!` replaces them by per-element materials.
`interface_stiffness = (k_n, k_s)` [Pa/m] (default `nothing`): ground-liner interface of finite stiffness on a mesh with
the slip topology (`meshkw` slip = true); its spring matrix (`interface_spring_part`) is added to every fd_solve system.
"""
function fd_model(; soil::Biot, liner=nothing, meshkw, hydraulics=Dict(:wall => :sealed, :surface => :sealed),
                  surface_x=Float64[], points=Tuple{Float64,Float64}[], pmlmat::Biot=soil, interface_stiffness=nothing)
    # the mesh takes the hydraulic conditions of the solve (refinement next to drained boundaries); before revision R1
    # the mesh used those of `meshkw` (sealed by default), so a drained wall was solved on the sealed-wall mesh
    mhyd = Dict{Symbol,Symbol}(k => v for (k, v) in hydraulics if v in (:sealed, :drained))
    mesh = opening_mesh(; meshkw..., hydraulics=mhyd)
    hyd = Dict(k => v for (k, v) in hydraulics if haskey(mesh.sets, k) && !isempty(mesh.sets[k]))
    w0 = 2pi
    inc0 = vertical_body(soil, w0; kind=:SV, hydraulic=get(hyd, :surface, :sealed))
    pre = run_geometry(; soil, liner, omega=w0, inc=inc0, mesh, pml=nothing, hydraulics=hyd, solve=false, interface_stiffness)
    if interface_stiffness !== nothing     # frequency-independent spring matrix, added to every fd_solve system
        mesh.info[:interface_stiffness] = interface_stiffness
        mesh.info[:interface_spring] = interface_spring_part(mesh, pre.dm, interface_stiffness)
    end
    mats = Any[pre.mats...]
    soil_int = [e for e in axes(mesh.E, 2) if mesh.region[e] === :interior && mesh.mat[e] == 1]
    Sop = strain_operator(mesh, pre.dm, soil_int)
    sn = mesh.sets[:surface]
    surf = [nearest_node(mesh, x, 0.0; nodes=sn) for x in surface_x]
    pts = [nearest_node(mesh, p[1], p[2]) for p in points]
    FDModel(mesh, mesh, pre.dm, pre.T, pre.g, pre.ps, mats, copy(mats), pmlmat, BitVector(pre.inint), soil_int, Sop, surf, pts,
            liner !== nothing)
end

"Element centroid (mean of the corner nodes)."
centroid(mesh::Mesh, e) = (sum(mesh.X[1, mesh.E[1:4, e]]) / 4, sum(mesh.X[2, mesh.E[1:4, e]]) / 4)

"Column layer containing depth y (ylines descending from 0); 0 below the column (half-space)."
function layer_index(ylines, y)
    y < ylines[end] && return 0
    i = searchsortedlast(-ylines, -y)     # ylines[i] >= y
    clamp(i, 1, length(ylines) - 1)
end

"""
    set_layered!(md, column; interior=nothing)

Per-element assembly materials: soil elements outside the DRM interior take the column material of their row (the
base material below the column); interior soil elements take `interior[i]` (i = index in md.soil_int) or, when
`interior === nothing`, their row material. Liner elements keep the liner. Returns md (a new FDModel).
"""
function set_layered(md::FDModel, col::BiotColumn; interior=nothing)
    ne = size(md.mesh.E, 2)
    emats = Vector{Any}(undef, ne)
    pos = Dict(e => i for (i, e) in enumerate(md.soil_int))
    for e in 1:ne
        if md.mesh.mat[e] == 2
            emats[e] = md.mats[2]; continue
        end
        if interior !== nothing && haskey(pos, e)
            emats[e] = interior[pos[e]]; continue
        end
        _, yc = centroid(md.mesh, e)
        i = layer_index(col.y, yc)
        emats[e] = i == 0 ? col.base : col.mats[i]
    end
    meq = Mesh(md.mesh.X, md.mesh.E, collect(1:ne), md.mesh.region, md.mesh.sets, md.mesh.info)
    FDModel(md.mesh, meq, md.dm, md.T, md.g, md.ps, md.mats, emats, md.pmlmat, md.inint, md.soil_int, md.Sop, md.surf, md.pts, md.liner)
end

"Layer boundaries of the 2-D mesh rows in the physical box (0 to -Ly): the y-lines of opening_mesh."
function mesh_ylines(md::FDModel)
    yl = md.mesh.info[:ylines]; Ly = md.mesh.info[:Ly]
    sort([y for y in yl if -Ly - 1e-12 <= y <= 0]; rev=true)
end

"""Multiaxial ratio of the PML of every earthquake-path model built by fd_model (layered or homogeneous; default
0.02; 0 gives the classical PML). With the classical layer, refining only the layer of a soft-over-stiff layered model
changed the lining moment by up to 3 % in a 16 m box and the equivalent-linear update with local properties did not
converge; with p = 0.02, 0.05 or 0.1 the moment is the same to 4-5 digits for 32-64 layers, the local update converges
monotonically in every box, and the bias against the classical 48 m box grows with p (1 Hz: about 0.1 % at 0.02,
0.2 % at 0.05, 0.3 % at 0.1); 0.02 is the smallest ratio tested (revision R1, Dec 2026; gate G100). The other paths
(Rayleigh, body-wave, problem files) keep the classical layer."""
const FD_PML_RATIO = Ref(0.02)

"Modal PML of the declared material at frequency omega (fixed mesh, attenuation 10, reach 0, multiaxial ratio FD_PML_RATIO)."
fd_pml(md::FDModel, omega) = design_body_pml(md.pmlmat, omega; x0=md.mesh.info[:Lx], y0=-md.mesh.info[:Ly], L=md.mesh.info[:Lpml], reach=0.0, multiaxial=FD_PML_RATIO[])

"Default linear backend of fd_solve (scripts may select :mumps)."
const FD_BACKEND = Ref(:umfpack)
"Algebraic acceptance limit of fd_solve (componentwise backward error); scripts may relax it explicitly."
const FD_MAX_BACKWARD_ERROR = Ref(DEFAULT_MAX_BACKWARD_ERROR)

"Solve the frequency model at omega for the incident provider `inc`; returns the raw solution vector."
function fd_solve(md::FDModel, omega, inc; backend=FD_BACKEND[], max_backward_error=FD_MAX_BACKWARD_ERROR[])
    FD_ASSEMBLY[] in (:original, :planned) || throw(ArgumentError("FD_ASSEMBLY must be :original or :planned"))
    plan = FD_ASSEMBLY[] === :planned ? fd_plan(md) : nothing
    A = assemble(md.meq, md.dm, md.emats, omega; pml=fd_pml(md, omega), ps=md.ps, plan=plan)
    Ks = get(md.mesh.info, :interface_spring, nothing)
    Ks === nothing || (A += Ks)
    f, _ = drm_force(md.meq, md.dm, md.emats, omega, inc; ps=md.ps)
    rp = FD_RELATIVE_UNKNOWNS[] ? relative_pairs(md.dm) : nothing
    cache = FD_REUSE[] ? fd_cache(md) : nothing
    x = try
        solve_constrained(A, f, md.T, md.g; backend, matrix_symmetry=:symmetric, max_backward_error, relative_pairs=rp,
                          refine=FD_REFINE[], cache)[1]
    catch err
        # explicit, counted fallback: a failed MUMPS factorization (e.g. workspace) is re-solved with UMFPACK
        # (also a marginal acceptance failure: the UMFPACK re-solve is accepted on its own backward error)
        backend === :mumps || rethrow()
        FD_FALLBACKS[] += 1
        solve_constrained(A, f, md.T, md.g; backend=:umfpack, matrix_symmetry=:symmetric, max_backward_error, relative_pairs=rp,
                          refine=FD_REFINE[])[1]
    end
    x
end
"""Reuse, across the frequencies of one model, the reduction T' A T (a fixed map of the values of A) and the MUMPS
symbolic analysis (solve_cache.jl); default false (unchanged). One cache per process, for the last model solved."""
const FD_REUSE = Ref(false)
const FD_CACHE = Ref{Any}(nothing)
"Solve cache of the model (new cache, and release of the previous one, when the constraint matrix changes)."
function fd_cache(md::FDModel)
    c = FD_CACHE[]
    c isa SolveCache && c.T === md.T && return c
    c isa SolveCache && release_cache!(c)
    FD_CACHE[] = SolveCache(md.T)
end

"Factorise fd_solve systems with w = W - U as unknown where possible (see `solve_constrained`); default false (unchanged)."
const FD_RELATIVE_UNKNOWNS = Ref(false)
"Maximum number of iterative-refinement steps of fd_solve (each accepted only if it lowers the backward error); default 1 (unchanged)."
const FD_REFINE = Ref(1)
"Number of fd_solve calls re-solved with UMFPACK after a MUMPS factorization or acceptance failure."
const FD_FALLBACKS = Ref(0)
"""Matrix assembly of fd_solve: `:original` (default, triplet assembly) or `:planned` (one `AssemblyPlan` per model,
reused for every frequency and equivalent-linear iteration; bitwise identical matrix)."""
const FD_ASSEMBLY = Ref(:original)
"Last plan of fd_solve in this process (one entry: a new model replaces it)."
const FD_PLAN = Ref{Any}(nothing)
"Plan of the model md: the cached plan when it matches the mesh, DofMap and material dof classes, else a new one."
function fd_plan(md::FDModel)
    c = FD_PLAN[]
    if c !== nothing
        try
            return check_plan(c, md.meq, md.dm, md.emats)
        catch err
            err isa ArgumentError || rethrow()
        end
    end
    FD_PLAN[] = nothing                       # release the old plan before building the new one
    plan = AssemblyPlan(md.meq, md.dm, md.emats)
    FD_PLAN[] = plan
    plan
end

"""
Observation vector of a solution: [N(theta); M(theta); p(theta_wall); ux at surface nodes; ux at points; strains].
Surface/point values are total fields (incident added at scattered-field nodes). Layout from `obs_layout`.
"""
function fd_observe(md::FDModel, x, inc; strains::Bool=false)
    out = ComplexF64[]
    if md.liner
        o = only(opening_observations(md.mesh, md.dm, md.mats, x; ps=md.ps))
        append!(out, o.liner.N, o.liner.M, o.wall.p)
    end
    for k in vcat(md.surf, md.pts)
        u = x[md.dm.U[1, k]]
        md.inint[k] || (u += field(inc, md.mesh.X[1, k], md.mesh.X[2, k]).U[1])
        push!(out, u)
    end
    strains && append!(out, md.Sop * x)
    out
end

function obs_layout(md::FDModel, x0)
    nl = 0; nw = 0; th = Float64[]; thw = Float64[]
    if md.liner
        o = only(opening_observations(md.mesh, md.dm, md.mats, x0; ps=md.ps))
        nl = length(o.liner.N); nw = length(o.wall.p); th = o.liner.theta; thw = o.wall.theta
    end
    ns = length(md.surf); np = length(md.pts)
    (; N=1:nl, M=nl+1:2nl, p=2nl+1:2nl+nw, surf=2nl+nw+1:2nl+nw+ns, pts=2nl+nw+ns+1:2nl+nw+ns+np,
       strain=2nl+nw+ns+np+1:2nl+nw+ns+np+3length(md.soil_int), theta=th, theta_wall=thw)
end

# ---------------------------------------------------------------------------------------------------------------
# Time-domain check: DRM operators, graded absorbing layer for the mixed Biot element, HHT with a general load.

"""
    drm_operators(mesh, dm, mats; ps=1, nq=3) -> (BK, BC, BM)

Sparse DRM coupling operators of the layer elements: the effective force of an incident field with nodal history
u0(t) is f(t) = BK u0 + BC u0' + BM u0'' (P_b = -X_be u0_e, P_e = +X_eb u0_b for X = K, C, M); in the frequency
domain (BK - i w BC - w^2 BM) u0 equals drm_force for materials assembled from K, C, M.
"""
function drm_operators(mesh::Mesh, dm::DofMap, mats; ps=1.0, nq=3)
    inint = falses(size(mesh.X, 2))
    for e in axes(mesh.E, 2)
        mesh.region[e] === :interior && (inint[mesh.E[:, e]] .= true)
    end
    trip = [(Int[], Int[], Float64[]) for _ in 1:3]
    for e in axes(mesh.E, 2)
        mesh.region[e] === :layer || continue
        nodes = mesh.E[:, e]; m = mats[mesh.mat[e]]
        KCM = element_KCM(mesh.X[:, nodes], m; ps=ps, nq=nq)
        d = elemdofs(dm, nodes, m)
        nl = Int[]
        for k in nodes; push!(nl, k, k); end
        if isbiot(m)
            for k in nodes; push!(nl, k, k); end
            haspdofs(m) && append!(nl, nodes[1:4])
        end
        isbd = [inint[k] for k in nl]; ib = findall(isbd); ie = findall(.!isbd)
        (isempty(ib) || isempty(ie)) && continue
        for (X, (I_, J_, V_)) in zip(KCM, trip)
            for (a, i) in enumerate(ib), (b, j) in enumerate(ie)
                v = X[i, j]; v == 0 && continue
                push!(I_, d[i]); push!(J_, d[j]); push!(V_, -v)       # P_b = -X_be u0_e
            end
            for (a, i) in enumerate(ie), (b, j) in enumerate(ib)
                v = X[i, j]; v == 0 && continue
                push!(I_, d[i]); push!(J_, d[j]); push!(V_, v)        # P_e = +X_eb u0_b
            end
        end
    end
    Tuple(sparse(I_, J_, V_, dm.n, dm.n) for (I_, J_, V_) in trip)
end

"""
    biot_absorbing(md; a0max, m=2)

Assembly copy of a homogeneous FDModel whose PML strips become a graded viscous absorbing layer (time domain): band
b = 1..Npml (absorbing_bands) carries DampedBiot(soil, a0max ((b - 1/2)/Npml)^m); regions :pml -> :absorb.
"""
function biot_absorbing(md::FDModel; a0max, m=2)
    haskey(md.mesh.info, :interface_spring) && throw(ArgumentError("The time-domain check does not support the spring interface"))
    mesh = md.mesh; soil = md.mats[1]
    band, _ = absorbing_bands(mesh)
    Np = mesh.info[:Npml]
    emats = Any[md.mats...]
    length(emats) < 2 && push!(emats, nothing)
    base = length(emats)
    for b in 1:Np
        push!(emats, DampedBiot(soil, a0max * ((b - 0.5) / Np)^m))
    end
    mat = copy(mesh.mat); reg = copy(mesh.region)
    for e in axes(mesh.E, 2)
        band[e] > 0 || continue
        mesh.mat[e] == 1 || error("Absorbing strip contains a non-soil element")
        reg[e] = :absorb; mat[e] = base + band[e]
    end
    meq = Mesh(mesh.X, mesh.E, mat, reg, mesh.sets, mesh.info)
    FDModel(md.mesh, meq, md.dm, md.T, md.g, md.ps, md.mats, emats, md.pmlmat, md.inint, md.soil_int, md.Sop, md.surf, md.pts, md.liner)
end

"""
    integrate_hht_load(K, C, M, T, force; dt, nsteps, alpha=0, record)

HHT-alpha (Abaqus form, beta = (1-a)^2/4, gamma = 1/2 - a, loads weighted (1+a)F_{n+1} - a F_n) of the constrained
system x = T y from rest, with the REDUCED load force(s) (= T' f(t_s), s = 0..nsteps). Returns the histories of the
raw dofs `record` ((nsteps+1) x length(record)).
"""
function integrate_hht_load(K, C, M, T, force; dt, nsteps, alpha=0.0, record::Vector{Int})
    hht(alpha)
    beta = (1 - alpha)^2 / 4; gamma = 0.5 - alpha
    Tt = sparse(transpose(T))
    Kr = Tt * K * T; Cr = Tt * C * T; Mr = Tt * M * T
    n = size(Kr, 1)
    Keff = Mr ./ (beta * dt^2) .+ ((1 + alpha) * gamma / (beta * dt)) .* Cr .+ (1 + alpha) .* Kr
    F = lu(Keff)
    u = zeros(n); v = zeros(n); a = zeros(n)
    Trec = T[record, :]
    H = zeros(nsteps + 1, length(record))
    fn = force(0)
    for s in 1:nsteps
        f1 = force(s)
        ut = u .+ dt .* v .+ (dt^2 * (0.5 - beta)) .* a
        vt = v .+ (dt * (1 - gamma)) .* a
        rhs = (1 + alpha) .* f1 .- alpha .* fn .+ Mr * (ut ./ (beta * dt^2)) .-
              (1 + alpha) .* (Cr * (vt .- (gamma / (beta * dt)) .* ut)) .+ alpha .* (Cr * v .+ Kr * u)
        unew = F \ rhs
        anew = (unew .- ut) ./ (beta * dt^2)
        vnew = vt .+ (gamma * dt) .* anew
        u, v, a, fn = unew, vnew, anew, f1
        H[s+1, :] .= Trec * u
    end
    H
end

"Raw dofs of the liner elements and of the soil elements touching the wall (enough for N, M and wall p)."
function wall_record_dofs(md::FDModel)
    mesh = md.mesh; wl = Set(mesh.sets[:wall]); rec = Int[]
    for e in axes(mesh.E, 2)
        (mesh.mat[e] == 2 || any(k in wl for k in mesh.E[:, e])) || continue
        append!(rec, elemdofs(md.dm, mesh.E[:, e], md.mats[mesh.mat[e]]))
    end
    sort!(unique(rec))
end

# ---------------------------------------------------------------------------------------------------------------
# Transfer functions and the 2-D equivalent-linear iteration.

"""
    fd_transfer(md, freqs, incfun; strains=false, verbose=false, backend=FD_BACKEND[])

Observation vectors (rows) at the frequencies `freqs` [Hz]; incfun(omega) returns the incident provider per unit
control amplitude (e.g. a scaled vertical_body or a ColumnField). `backend` = linear solver of every frequency,
`:umfpack` (default) or `:mumps` (symmetric factorization; needs MUMPS.jl), passed to `fd_solve`.
"""
function fd_transfer(md::FDModel, freqs, incfun; strains::Bool=false, verbose::Bool=false, backend::Symbol=FD_BACKEND[])
    rows = Vector{Vector{ComplexF64}}(undef, length(freqs))
    t0 = time()
    for (i, f) in enumerate(freqs)
        w = 2pi * f; inc = incfun(w)
        x = fd_solve(md, w, inc; backend)
        rows[i] = fd_observe(md, x, inc; strains)
        verbose && (i == 1 || i % 20 == 0) && (@printf("    f = %.4f Hz (%d/%d), %.1f s\n", f, i, length(freqs), time() - t0); flush(stdout))
    end
    permutedims(reduce(hcat, rows))
end

"Scaled incident provider (amplitude factor s applied to all fields used by the DRM)."
struct ScaledIncident{T}
    inc::T
    s::ComplexF64
    omega::Float64
    medium::Nothing
end
ScaledIncident(inc, s) = ScaledIncident(inc, ComplexF64(s), Float64(inc.omega), nothing)
function field(si::ScaledIncident, x, y)
    f = field(si.inc, x, y)
    (; U=si.s .* f.U, W=si.s .* f.W, p=si.s * f.p, gU=si.s .* f.gU)
end

"Vertical SV of the homogeneous half-space per unit free-field surface displacement Ux(0,0) (control :surface)."
function sv_surface_control(soil, omega; hydraulic=:sealed)
    inc = vertical_body(soil, omega; kind=:SV, hydraulic)
    ScaledIncident(inc, 1 / field(inc, 0.0, 0.0).U[1])
end

"""Max over time of the element shear-strain measure (3 TF columns each): `gamma = :mohr` (default) maximum engineering
shear strain sqrt((exx-eyy)^2 + gxy^2); `:xy` |gxy| (the horizontal-plane measure of the column); `:octahedral` the
plane-strain octahedral shear strain scaled to gamma in simple shear, sqrt(2/3 ((exx-eyy)^2 + exx^2 + eyy^2 + 1.5 gxy^2))."""
function element_gamma_max(Hs::AbstractMatrix, spec::RecordSpectrum; input=:acceleration, taper=f -> 1.0, gamma::Symbol=:mohr)
    gamma in (:mohr, :xy, :octahedral) || throw(ArgumentError("gamma must be :mohr, :xy or :octahedral"))
    ne = size(Hs, 2) ÷ 3
    g = zeros(ne)
    for i in 1:ne
        y = synthesize(view(Hs, :, 3i-2:3i), spec; input, taper)
        exx = view(y, :, 1); eyy = view(y, :, 2); gxy = view(y, :, 3)
        g[i] = gamma === :mohr ? maximum(sqrt.((exx .- eyy) .^ 2 .+ gxy .^ 2)) :
               gamma === :xy ? maximum(abs, gxy) :
               # plane strain (ezz = 0) octahedral shear strain scaled to equal gamma in simple shear
               maximum(sqrt.((2 / 3) .* ((exx .- eyy) .^ 2 .+ exx .^ 2 .+ eyy .^ 2 .+ 1.5 .* gxy .^ 2)))
    end
    g
end

"""
    eql_rows(md, col) -> (; rowmat, skel, rowGG, rowxi)

Row (column) material of every interior soil element, its underlying Biot skeleton material, and the row modulus
ratio and damping relative to that skeleton. Rows that are `Biot` materials keep their own properties; `EQBiot` rows
use the small-strain material they were built on (`m.base`), so layered columns keep every row's material. For a
homogeneous column (all rows built on `col.base`) the result is identical to using `col.base` for every element (revision R1; before, every element was rebuilt
from `col.base`, which replaced the material of a layered row inside the updated region).
"""
function eql_rows(md::FDModel, col::BiotColumn)
    base = col.base
    rowmat = Any[]; skel = Any[]
    for e in md.soil_int
        i = layer_index(col.y, centroid(md.mesh, e)[2]); m = i == 0 ? base : col.mats[i]
        push!(rowmat, m)
        if m isa Biot
            push!(skel, m)
        elseif m isa EQBiot
            push!(skel, m.base)
        else
            throw(ArgumentError("Unsupported row material $(typeof(m))"))
        end
    end
    rowGG = [rowmat[j] isa EQBiot ? rowmat[j].Gsec / skel[j].G : 1.0 for j in eachindex(rowmat)]
    rowxi = [rowmat[j] isa EQBiot ? rowmat[j].xi : 0.0 for j in eachindex(rowmat)]
    (; rowmat, skel, rowGG, rowxi)
end

"""
    eql_tunnel(md, col, curves_of, spec, fc; input=:acceleration, control=:outcrop, Rgamma, tol=0.02, maxit=20,
               taper, linear=false, verbose=false, init=:row, weight=nothing, transfer=fd_transfer, relax=1.0)

2-D equivalent-linear iteration with the layered column free field: the column `col` (strain-compatible, fixed)
provides the DRM incident field (control motion as in column_solve) and the materials outside the DRM interior;
every interior soil element carries its own EQBiot, initialised with its row material, updated from its maximum
engineering shear strain (centre point, gamma_eff = Rgamma gamma_max) with curves_of(i) (i: index in md.soil_int).
Frequencies: coarse grid fc [Hz] (solves), complex cubic-spline interpolation to the bins of `spec`.
Converged when G and xi change by less than tol in every interior element. `linear=true`: one pass, no update.
`init`: interior start values from the row (column) materials (`:row`), the small-strain curves (`:small_strain`) or
given per-element values (GG=..., xi=...), taken as given except that elements with weight 0 take the row values of the
present column; the converged state may depend on the start where the iteration is not contractive.
`weight` (optional, per interior soil element, in [0, 1]): the updated G/Gmax and xi of element i are
row + weight[i] (curve value - row), i.e. weight 0 keeps the column (free-field) properties of the row (e.g. a
buffer next to the DRM boundary), weight 1 is the plain update (default: all 1, `nothing`).
`transfer`: the frequency sweep (default fd_transfer; a script may pass a parallel equivalent).
`backend`: linear solver of the default sweep, `:umfpack` (default) or `:mumps` (an explicit option; the global
`FD_BACKEND` sets its default).
`relax` (in (0, 1], default 1): under-relaxation of the property update, G and xi <- old + relax (new - old), where
new is the strain-compatible (and weighted) value; relax = 1 is the plain update. The convergence test always
compares the strain-compatible values with the current ones, so it does not depend on `relax`. Under strong shaking
(G/Gmax of order 0.1) the plain update can oscillate; relax = 0.5 was used then (PROTOCOL addendum 10).
`variable` (plan Phase 2b): `:props` (default) iterates on (G/Gmax, xi); `:strain` iterates on s = log(gamma_eff) per
element, with G/Gmax and xi always read from the curves at the same strain (then weighted), so the two cannot drift
apart under acceleration. The first iteration is the plain update; relaxation and Anderson acceleration act on s.
The convergence test is unchanged (strain-compatible G and xi against the current ones), except that with
`variable = :strain` the strain-compatible values are read at the clamped effective strain clamp(gamma_eff,
GAMMA_FLOOR, 1) that the update uses (revision R1, Dec 2026), so that a run at a fixed point on a clamp is reported
converged; `:props` is unchanged.
"""
function eql_tunnel(md::FDModel, col::BiotColumn, curves_of, spec::RecordSpectrum, fc; input=:acceleration,
                    control=:outcrop, Rgamma=0.65, tol=0.02, maxit=20, taper=f -> 1.0, linear=false, verbose=false,
                    init=:row, weight=nothing, transfer=fd_transfer, relax=1.0, average::Symbol=:element,
                    avg_length::Real=0.0, anderson::Int=0, measure::Symbol=:max, backend::Symbol=FD_BACKEND[], variable::Symbol=:props, gamma::Symbol=:mohr)
    0 < relax <= 1 || throw(ArgumentError("relax must lie in (0, 1]"))
    variable in (:props, :strain) || throw(ArgumentError("variable must be :props or :strain"))
    average in (:element, :patch, :length) || throw(ArgumentError("average must be :element, :patch or :length"))
    average === :length && !(avg_length > 0) && throw(ArgumentError("average = :length needs avg_length > 0 (m)"))
    measure in (:max, :weighted) || throw(ArgumentError("measure must be :max or :weighted"))
    anderson >= 0 || throw(ArgumentError("anderson (depth) must be >= 0"))
    init in (:row, :small_strain) || (init isa NamedTuple && length(init.GG) == length(init.xi) == length(md.soil_int)) ||
        throw(ArgumentError("init must be :row, :small_strain or (GG=..., xi=...) per interior soil element"))
    all(f -> taper(f) == 0 || fc[1] <= f <= fc[end], spec.f) || throw(ArgumentError("Taper must vanish outside the solved band"))
    nint = length(md.soil_int)
    weight === nothing || (length(weight) == nint && all(w -> 0 <= w <= 1, weight)) ||
        throw(ArgumentError("weight must give a value in [0, 1] per interior soil element"))
    rows = eql_rows(md, col); skel = rows.skel; rowGG = rows.rowGG; rowxi = rows.rowxi
    curves = [curves_of(i) for i in 1:nint]
    GG = init isa NamedTuple ? Float64.(collect(init.GG)) : init === :row ? copy(rowGG) : [initial_ratio(c) for c in curves]
    xi = init isa NamedTuple ? Float64.(collect(init.xi)) : init === :row ? copy(rowxi) : [damping_ratio(c, 0.0) for c in curves]
    if weight !== nothing && !(init isa NamedTuple)
        # elements with weight w hold row + w (start - row) from the start
        GG = rowGG .+ weight .* (GG .- rowGG); xi = rowxi .+ weight .* (xi .- rowxi)
    elseif weight !== nothing
        # given values (init = (GG=..., xi=...), e.g. the result of a previous weighted run, possibly at another PGA) are
        # taken as they are, except that elements with weight 0 take the row values of the present column
        fz = weight .== 0
        GG[fz] .= rowGG[fz]; xi[fz] .= rowxi[fz]
    end
    history = Any[]; converged = false
    local mdl, Hc, lay, GGs, xis, GGt, xit
    incfun(w) = ColumnField(column_solve(col, w; control))
    Spatch, earea = average === :length ? length_average_operator(md, avg_length) : patch_average_operator(md)
    ast = anderson > 0 ? AndersonState(anderson) : nothing
    sstate = nothing                                      # log effective strain (variable = :strain)
    GGlo = [modulus_ratio(c, 1.0) for c in curves]          # bounds of the accelerated iterate: curve values at 100 % strain
    GGhi = [initial_ratio(c) for c in curves]               # and at zero strain (1, or f for GmaxScaled)
    xihi = [damping_ratio(c, 1.0) for c in curves]
    for it in 1:maxit
        interior = Any[EQBiot(skel[i], GG[i] * skel[i].G, xi[i]) for i in 1:nint]
        mdl = set_layered(md, col; interior)
        GGs, xis = copy(GG), copy(xi)            # properties of this solve (returned with its transfer functions)
        t0 = time()
        Hc = transfer === fd_transfer ? transfer(mdl, fc, incfun; strains=true, verbose, backend) :
             transfer(mdl, fc, incfun; strains=true, verbose)
        x0 = zeros(ComplexF64, md.dm.n)
        lay = obs_layout(md, x0)
        Hs = interpolate_tf(fc, Hc[:, lay.strain], spec)
        gmax = element_gamma_max(Hs, spec; input, taper, gamma)
        gef = Rgamma .* (average === :element ? gmax : Spatch * gmax)
        # variable = :strain: targets at the clamped strain of the update (identical where gef lies in [GAMMA_FLOOR, 1])
        gtg = variable === :strain ? clamp.(gef, GAMMA_FLOOR, 1.0) : gef
        GGn = [modulus_ratio(curves[i], gtg[i]) for i in 1:nint]
        xin = [damping_ratio(curves[i], gtg[i]) for i in 1:nint]
        GGt, xit = copy(GGn), copy(xin)            # unweighted values requested by the strain of this solve
        if weight !== nothing
            GGn = rowGG .+ weight .* (GGn .- rowGG); xin = rowxi .+ weight .* (xin .- rowxi)
        end
        rG = abs.(GGn .- GG) ./ GG; rx = abs.(xin .- xi) ./ max.(xi, eps())
        dG = maximum(rG); dx = maximum(rx)
        # strain-energy weights (area x G x gamma^2) over the active (updated) elements: elements that carry little
        # energy do not control the weighted measure, and frozen elements (weight 0) do not dilute it
        act = weight === nothing ? trues(nint) : weight .> 0
        we = earea .* GG .* [sk.G for sk in skel] .* gef .^ 2 .* act; Swe = sum(we)
        wG, wx = Swe > 0 ? (we ./= Swe; (sqrt(sum(we .* rG .^ 2)), sqrt(sum(we .* rx .^ 2)))) : (dG, dx)
        nosc = it == 1 ? 0 : count((GGn .- GG) .* (GG .- history[end].GG) .< 0)
        push!(history, (; iteration=it, max_dG=dG, max_dxi=dx, wrms_dG=wG, wrms_dxi=wx, n_sign_change=nosc, GG=copy(GG), xi=copy(xi),
                         gamma_max=gmax, seconds=time() - t0))
        verbose && (@printf("  2-D EQL iteration %d: max dG/G %.4f, max dxi/xi %.4f, weighted rms %.4f / %.4f, sign changes %d (%.0f s)\n",
                            it, dG, dx, wG, wx, nosc, time() - t0); flush(stdout))
        converged = measure === :max ? (dG < tol && dx < tol) : (wG < tol && wx < tol)
        (linear || converged) && break
        if variable === :strain
            sn = log.(clamp.(gef, GAMMA_FLOOR, 1.0))
            if it == 1 || sstate === nothing
                s_ = sn                                          # first iteration: plain update
            elseif ast === nothing
                s_ = relaxed_update(sstate, sn, relax)
            else
                s_ = anderson_step!(ast, sstate, sn, relax)
            end
            sstate = clamp.(s_, log(GAMMA_FLOOR), 0.0)
            ge = exp.(sstate)
            GG = [modulus_ratio(curves[i], ge[i]) for i in 1:nint]; xi = [damping_ratio(curves[i], ge[i]) for i in 1:nint]
            if weight !== nothing
                GG = rowGG .+ weight .* (GG .- rowGG); xi = rowxi .+ weight .* (xi .- rowxi)
            end
        elseif ast === nothing
            GG = relaxed_update(GG, GGn, relax); xi = relaxed_update(xi, xin, relax)
        else
            xn = anderson_step!(ast, vcat(GG, xi), vcat(GGn, xin), relax)
            GG = clamp.(xn[1:nint], GGlo, GGhi); xi = clamp.(xn[nint+1:end], 0.0, xihi)
        end
    end
    # Return the properties of the last solve, consistent with model and H; when the iteration stopped at maxit
    # without convergence, the next update that was not solved is returned separately (GG_next, xi_next).
    (; model=mdl, H=Hc, layout=lay, GG=GGs, xi=xis, GG_next=GG, xi_next=xi, rowGG, rowxi, GG_target=GGt, xi_target=xit,
       history, converged, iterations=length(history), relax, average, avg_length, anderson, measure, variable, gamma)
end

# ---------------------------------------------------------------------------------------------------------------
# Extent of the updated region (revision R1, Dec 2026): zone weights, run summary and convergence verdict.

"""
    eql_zone_weights(md; b0, bt, z0=0, zt=0) -> Vector{Float64}

Update weight of each interior soil element (md.soil_int): 0 within b0 [m] of the DRM sides and base, a cosine ramp
to 1 over the next bt [m], 1 beyond (the boundary zone of the two-dimensional iteration; `weight` of eql_tunnel).
Optional surface zone (z0, zt > 0): the weight is multiplied by 0 above depth z0 (element centroid), a cosine ramp
to 1 at depth z0 + zt, and 1 below, so that the near-surface soil keeps the strain-compatible properties of the
free-field column. z0 = zt = 0 (default) leaves the weights unchanged. Optional radial zone (r0 finite): the weight
is multiplied by 1 within r0 of the centre of the opening, a cosine ramp to 0 at r0 + rt, and 0 beyond.
"""
function eql_zone_weights(md::FDModel; b0::Real, bt::Real, z0::Real=0.0, zt::Real=0.0, r0::Real=Inf, rt::Real=0.0)
    b0 >= 0 && bt >= 0 || throw(ArgumentError("b0 and bt must be nonnegative"))
    z0 >= 0 && zt >= 0 || throw(ArgumentError("z0 and zt must be nonnegative"))
    r0 > 0 && rt >= 0 || throw(ArgumentError("r0 must be positive and rt nonnegative"))
    # centre of the opening (needed only by the radial zone; a model without one opening cannot use it)
    if isfinite(r0)
        haskey(md.mesh.info, :yc) || throw(ArgumentError("the radial zone needs a model with one opening (mesh info :yc)"))
        yc = md.mesh.info[:yc]; xc = md.mesh.info[:xc]
    end
    ramp(s, a, t) = s <= a ? 0.0 : (t == 0 || s >= a + t) ? 1.0 : 0.5 - 0.5cos(pi * (s - a) / t)
    [begin
        w = ramp(drm_distance(md, e), b0, bt)
        # surface zone (revision R1): the soil within depth z0 of the ground surface (element centroid) keeps the
        # strain-compatible properties of the free-field column, with a cosine ramp to the full update at z0 + zt
        c = centroid(md.mesh, e)
        z0 + zt > 0 && (w *= ramp(-c[2], z0, zt))
        # radial zone (revision R1): full update within r0 of the centre of the opening, cosine ramp to 0 at r0 + rt,
        # the column properties beyond
        isfinite(r0) && (w *= 1 - ramp(hypot(c[1] - xc, c[2] - yc), r0, rt))
        w
    end for e in md.soil_int]
end

"""
    eql_summary(md, r, spec, fc; input=:acceleration, taper=f -> 1.0, radius=2R, crown_band=R/2)

Quantities that decide whether the updated region is large enough, from an eql_tunnel result `r` (transfer
functions r.H at the frequencies fc, final r.GG): peak thrust and moment over the liner and time, the smallest G/G0 of
the interior soil within `radius` of the centre of the opening, the area-weighted mean G/G0 of the soil within `crown_band` above
the crown (|x| <= R/2), and the fraction of interior soil elements that are fully updated (weight 1 if `r` carries
none, else from `weight`).
"""
function eql_summary(md::FDModel, r, spec::RecordSpectrum, fc; input=:acceleration, taper=f -> 1.0,
                     radius=2 * md.mesh.info[:R], crown_band=md.mesh.info[:R] / 2, weight=nothing)
    md.liner || throw(ArgumentError("eql_summary needs a lined opening"))
    R = md.mesh.info[:R]; yc = md.mesh.info[:yc]
    lay = obs_layout(md, zeros(ComplexF64, md.dm.n))
    cols = vcat(collect(lay.N), collect(lay.M))
    Y = synthesize(interpolate_tf(fc, r.H[:, cols], spec), spec; input, taper)
    nN = length(lay.N)
    cen = [centroid(md.mesh, e) for e in md.soil_int]
    near = [i for i in eachindex(cen) if hypot(cen[i][1], cen[i][2] - yc) <= radius]
    crown = [i for i in eachindex(cen) if abs(cen[i][1]) <= R / 2 && yc + R <= cen[i][2] <= yc + R + crown_band]
    isempty(near) && throw(ArgumentError("No interior soil element within the radius"))
    (; N=maximum(abs, Y[:, 1:nN]), M=maximum(abs, Y[:, nN+1:end]), GG_min_near=minimum(r.GG[near]),
       GG_crown=isempty(crown) ? NaN : (ac = [corner_area(md.mesh, md.soil_int[i]) for i in crown]; sum(ac .* r.GG[crown]) / sum(ac)),
       updated_fraction=weight === nothing ? 1.0 : count(==(1.0), weight) / length(weight))
end

"""
    eql_region_convergence(summaries; tol=0.05, keys=(:M, :N, :GG_min_near, :GG_crown))

Relative changes of the eql_summary quantities for runs with an increasing updated region (larger box or smaller
boundary zone), in that order: successive (`changes`) and every run against the largest (`cumulative`). `converged`
is true only when every run converged (summaries carry `converged`) and every cumulative change is below tol, so a
drift spread over several steps is not hidden (revision R1; before, only the last two runs were compared).
Practical check of reviewer request R1-3: enlarge the fully updated region until the peak moment and the properties
near the crown change by less than the tolerance.
"""
function eql_region_convergence(summaries; tol::Real=0.05, keys=(:M, :N, :GG_min_near, :GG_crown))
    length(summaries) >= 2 || throw(ArgumentError("At least two runs are needed"))
    all(s -> hasproperty(s, :converged), summaries) || throw(ArgumentError("Every summary needs its iteration status (converged)"))
    ch = [Dict(k => abs(getfield(summaries[j+1], k) - getfield(summaries[j], k)) / abs(getfield(summaries[j], k)) for k in keys)
          for j in 1:length(summaries)-1]
    # every run against the largest region (the last): a drift spread over several steps is not hidden
    L = summaries[end]
    cum = [Dict(k => abs(getfield(L, k) - getfield(summaries[j], k)) / abs(getfield(L, k)) for k in keys) for j in 1:length(summaries)-1]
    ok = all(s -> s.converged, summaries) && all(c -> all(v -> isfinite(v) && v < tol, values(c)), cum)
    (; changes=ch, last=ch[end], cumulative=cum, converged=ok, all_runs_converged=all(s -> s.converged, summaries), tol)
end

"Lower bound of the effective strain in the log-strain iteration (variable = :strain)."
const GAMMA_FLOOR = 1e-9

"Area of element e from its four corner nodes (shoelace formula)."
function corner_area(mesh::Mesh, e)
    x = mesh.X[1, mesh.E[1:4, e]]; y = mesh.X[2, mesh.E[1:4, e]]
    abs(sum(x[i] * y[mod1(i + 1, 4)] - x[mod1(i + 1, 4)] * y[i] for i in 1:4)) / 2
end

"""
    patch_average_operator(md) -> (S, area)

Row-normalised sparse operator over the interior soil elements `md.soil_int`: (S g)[i] is the area-weighted mean of
g over element i and the interior soil elements that share at least one node with it (its patch). Used to average
the effective shear strain before the property update (plan Phase 2), which removes element-to-element alternation;
the patch shrinks with the mesh, so the averaged strain tends to the element strain under refinement.
"""
function patch_average_operator(md::FDModel)
    elems = md.soil_int; n = length(elems)
    area = [corner_area(md.mesh, e) for e in elems]
    bynode = Dict{Int,Vector{Int}}()
    for (i, e) in enumerate(elems), nd in md.mesh.E[:, e]
        push!(get!(bynode, nd, Int[]), i)
    end
    I_ = Int[]; J_ = Int[]; V_ = Float64[]
    for (i, e) in enumerate(elems)
        nb = unique(reduce(vcat, [bynode[nd] for nd in md.mesh.E[:, e]]))
        wsum = sum(area[nb])
        for j in nb
            push!(I_, i); push!(J_, j); push!(V_, area[j] / wsum)
        end
    end
    sparse(I_, J_, V_, n, n), area
end

"""
    eql_strain_map(md, col, curves_of, spec, fc, s; Rgamma, weight=nothing, input=:acceleration, control=:outcrop,
                   taper=f -> 1.0, transfer=fd_transfer, backend=FD_BACKEND[], gamma=:mohr) -> NamedTuple

One equivalent-linear update written in the log effective strain s (one value per interior soil element): the
properties G/Gmax and xi are read from the curves at exp(s) and blended with the row (column) properties by `weight`
exactly as in eql_tunnel; the model is solved over fc, and the new log effective strain log(Rgamma gamma_max) is
returned (gamma_max averaged as in eql_tunnel for `average` = :patch or :length; `S` may pass the operator) (clamped to [GAMMA_FLOOR, 1] as in eql_tunnel, variable = :strain). The fixed points of this map are the
equivalent-linear solutions, and the plain iteration of eql_tunnel converges near a fixed point when the spectral
radius of the Jacobian of the map is below one (see eql_jacobian_arnoldi).
Returns (; s, GG, xi, gmax, H, model, layout).
"""
function eql_strain_map(md::FDModel, col::BiotColumn, curves_of, spec::RecordSpectrum, fc, s::AbstractVector; Rgamma,
                        weight=nothing, input=:acceleration, control=:outcrop, taper=f -> 1.0, transfer=fd_transfer,
                        backend::Symbol=FD_BACKEND[], gamma::Symbol=:mohr, average::Symbol=:element, avg_length::Real=0.0,
                        S=nothing)
    nint = length(md.soil_int); length(s) == nint || throw(ArgumentError("s needs one value per interior soil element"))
    rows = eql_rows(md, col); skel = rows.skel; rowGG = rows.rowGG; rowxi = rows.rowxi
    curves = [curves_of(i) for i in 1:nint]
    ge = exp.(s)
    GG = [modulus_ratio(curves[i], ge[i]) for i in 1:nint]; xi = [damping_ratio(curves[i], ge[i]) for i in 1:nint]
    if weight !== nothing
        GG = rowGG .+ weight .* (GG .- rowGG); xi = rowxi .+ weight .* (xi .- rowxi)
    end
    interior = Any[EQBiot(skel[i], GG[i] * skel[i].G, xi[i]) for i in 1:nint]
    mdl = set_layered(md, col; interior)
    incfun(w) = ColumnField(column_solve(col, w; control))
    Hc = transfer === fd_transfer ? transfer(mdl, fc, incfun; strains=true, verbose=false, backend) :
         transfer(mdl, fc, incfun; strains=true, verbose=false)
    lay = obs_layout(md, zeros(ComplexF64, md.dm.n))
    Hs = interpolate_tf(fc, Hc[:, lay.strain], spec)
    gmax = element_gamma_max(Hs, spec; input, taper, gamma)
    average in (:element, :patch, :length) || throw(ArgumentError("average must be :element, :patch or :length"))
    Sop = average === :element ? nothing : S !== nothing ? S :
          average === :length ? length_average_operator(md, avg_length)[1] : patch_average_operator(md)[1]
    gav = Sop === nothing ? gmax : Sop * gmax
    (; s=log.(clamp.(Rgamma .* gav, GAMMA_FLOOR, 1.0)), GG, xi, gmax, H=Hc, model=mdl, layout=lay)
end

"""
    eql_jacobian_arnoldi(F, s0; k=8, eps=0.02, mask=trues(length(s0)), F0=F(s0), v0=nothing) -> NamedTuple

Arnoldi estimate of the dominant eigenvalues of the Jacobian J = dF/ds of the strain map F (e.g. a closure of
eql_strain_map returning the new log strain) at s0, with finite-difference products J v = (F(s0 + eps v) - F0) / eps
(eps in log strain, |v| = 1 in the Euclidean norm over the elements of `mask`; other entries of v are zero). k
products, each one solve of the model. Returns the Ritz values (sorted by modulus, largest first), the Ritz vector of the
largest one (normalised so that its largest component is 1; real and imaginary parts `vector`, `vector_im`), the
residual of every Ritz pair (`ritz_residuals`, |h_{k+1,k} y_k|), the Hessenberg matrix and h_{k+1,k} (`residual`).
For a nonnormal J a small Ritz residual does not by itself bound the eigenvalue error; vary eps, k and the start.
The plain fixed-point iteration is locally convergent when every eigenvalue has modulus below one; under-relaxation
x <- x + r (F(x) - x) maps an eigenvalue lambda to 1 + r (lambda - 1), which cures real negative eigenvalues below -1
but not real eigenvalues above +1.
"""
function eql_jacobian_arnoldi(F, s0::AbstractVector; k::Int=8, eps::Real=0.02, mask=trues(length(s0)), F0=nothing, v0=nothing, rng_seed::Int=1)
    n = length(s0); idx = findall(mask); m = length(idx)
    f0 = F0 === nothing ? F(s0) : F0
    V = zeros(m, k + 1); Hh = zeros(k + 1, k)
    v = v0 === nothing ? (x = [sin(1.7j + rng_seed) + 0.3cos(5.3j) for j in 1:m]; x) : Float64.(collect(v0[idx]))
    V[:, 1] = v ./ norm(v)
    kk = k
    for j in 1:k
        full = zeros(n); full[idx] = V[:, j]
        w = ((F(s0 .+ eps .* full) .- f0) ./ eps)[idx]
        for i in 1:j                                   # modified Gram-Schmidt, twice
            Hh[i, j] = dot(V[:, i], w); w .-= Hh[i, j] .* V[:, i]
        end
        for i in 1:j
            c = dot(V[:, i], w); Hh[i, j] += c; w .-= c .* V[:, i]
        end
        Hh[j+1, j] = norm(w)
        if Hh[j+1, j] < 1e-12
            kk = j; break
        end
        V[:, j+1] = w ./ Hh[j+1, j]
    end
    Hk = Hh[1:kk, 1:kk]
    E = eigen(Hk)
    o = sortperm(abs.(E.values); rev=true)
    vals = E.values[o]
    # residual of each Ritz pair: |h_{k+1,k} y_k| (|y| = 1), the norm of J v - lambda v for the Ritz vector v = V y
    ritzres = [abs(Hh[kk+1, kk] * E.vectors[kk, o[j]]) / norm(E.vectors[:, o[j]]) for j in eachindex(o)]
    y = E.vectors[:, o[1]]
    zc = zeros(ComplexF64, n); zc[idx] = V[:, 1:kk] * y; zc ./= zc[argmax(abs.(zc))]   # phase: largest component real
    (; values=vals, ritz_residuals=ritzres, vector=real.(zc), vector_im=imag.(zc), H=Hk, residual=Hh[kk+1, kk], k=kk, eps, f0)
end

"""
    length_average_operator(md, l) -> (S, area)

Row-normalised sparse operator over the interior soil elements `md.soil_int` for averaging over a fixed physical
length: (S g)[i] = sum_j w_ij g_j / sum_j w_ij with w_ij = A_j (1 - r_ij^2 / l^2)^2 for r_ij < l (bell-shaped
weight of nonlocal continua; r_ij: distance of the element centroids, A_j: element area). Near the free surface, the
opening and the DRM boundary the weights are renormalised over the soil elements that exist. Unlike the patch
average, the averaging region does not shrink with the mesh, so the strain that enters the property update, and with
it the converged equivalent-linear state, is intended not to depend on the element size once the elements are smaller
than l. (Revision R1: this does not stabilize the update on refined meshes near the free surface; see eql_tunnel.)
"""
function length_average_operator(md::FDModel, l::Real)
    elems = md.soil_int; n = length(elems)
    area = [corner_area(md.mesh, e) for e in elems]
    C = [centroid(md.mesh, e) for e in elems]
    key(c) = (floor(Int, c[1] / l), floor(Int, c[2] / l))
    cells = Dict{Tuple{Int,Int},Vector{Int}}()
    for i in 1:n
        push!(get!(cells, key(C[i]), Int[]), i)
    end
    I_ = Int[]; J_ = Int[]; V_ = Float64[]
    for i in 1:n
        (kx, ky) = key(C[i]); js = Int[]; ws = Float64[]
        for dx in -1:1, dy in -1:1
            for j in get(cells, (kx + dx, ky + dy), Int[])
                r2 = (C[i][1] - C[j][1])^2 + (C[i][2] - C[j][2])^2
                r2 < l^2 || continue
                push!(js, j); push!(ws, area[j] * (1 - r2 / l^2)^2)
            end
        end
        ws ./= sum(ws)                                   # element i itself is always included (r = 0)
        append!(I_, fill(i, length(js))); append!(J_, js); append!(V_, ws)
    end
    sparse(I_, J_, V_, n, n), area
end

"""
    AndersonState(depth)

Anderson acceleration (type II, Walker & Ni 2011) of the fixed-point map x -> g(x) of the equivalent-linear property
update, x = [G/Gmax; xi] over the interior elements. With residual f = g(x) - x and the last `depth` differences
dF, dG, the next iterate is g - dG c - (1 - beta)(f - dF c), c = argmin |f - dF c|; beta is the mixing (the `relax`
of eql_tunnel). Restarts (clears its history) when the residual grows by more than `restart` times.
"""
mutable struct AndersonState
    depth::Int
    restart::Float64
    xs::Vector{Vector{Float64}}
    gs::Vector{Vector{Float64}}
    fnorm::Float64
end
AndersonState(depth::Int; restart=2.0) = AndersonState(depth, restart, Vector{Float64}[], Vector{Float64}[], Inf)

function anderson_step!(st::AndersonState, x::Vector{Float64}, g::Vector{Float64}, beta::Real)
    f = g .- x; fn = norm(f)
    if fn > st.restart * st.fnorm
        empty!(st.xs); empty!(st.gs)
    end
    st.fnorm = fn
    push!(st.xs, copy(x)); push!(st.gs, copy(g))
    length(st.xs) > st.depth + 1 && (popfirst!(st.xs); popfirst!(st.gs))
    m = length(st.xs) - 1
    m == 0 && return x .+ beta .* f
    fs = [st.gs[k] .- st.xs[k] for k in 1:m+1]
    dF = reduce(hcat, [fs[k+1] .- fs[k] for k in 1:m]); dG = reduce(hcat, [st.gs[k+1] .- st.gs[k] for k in 1:m])
    # least squares with column pivoting: tolerates a rank-deficient history (e.g. near convergence)
    c = try qr(dF, ColumnNorm()) \ f catch; fill(NaN, m) end
    xn = g .- dG * c .- (1 - beta) .* (f .- dF * c)
    if !all(isfinite, xn)                      # fall back to the relaxed update and restart the history
        empty!(st.xs); empty!(st.gs)
        return x .+ beta .* f
    end
    xn
end

"""
    relaxed_update(old, new, relax)

Property update of the equivalent-linear iteration: `old + relax (new - old)` element by element, with
`0 < relax <= 1`. `relax = 1` returns `new` itself (the plain update, bitwise unchanged).
"""
function relaxed_update(old::AbstractVector, new::AbstractVector, relax::Real)
    0 < relax <= 1 || throw(ArgumentError("relax must lie in (0, 1]"))
    length(old) == length(new) || throw(DimensionMismatch("old and new must have the same length"))
    relax == 1 && return new
    old .+ relax .* (new .- old)
end

# ---------------------------------------------------------------------------------------------------------------
# Newton-Krylov solution of the equivalent-linear fixed point and continuation in the input amplitude (revision R1,
# Dec 2026). The plain update s <- F(s) of the log effective strain cannot converge where the Jacobian of F has real
# eigenvalues above one (refined meshes); the fixed point R(s) = s - F(s) = 0 is then solved directly.

"Vector part of a strain-map value: the value itself, or its field `s` (eql_strain_map returns a NamedTuple)."
_map_vector(y::NamedTuple) = Float64.(collect(y.s))
_map_vector(y::AbstractVector) = Float64.(collect(y))
"Full strain-map output kept for the caller (a NamedTuple such as that of eql_strain_map), or nothing for a vector."
_map_output(y::NamedTuple) = y
_map_output(y) = nothing

"""
    _fd_gmres(Aop, b, x0, kmax, eta) -> (; x, iterations, relres, relres0, Hk, resvec, singular)

GMRES without restart and without preconditioner for A x = b, with A applied by `Aop` (in eql_newton_krylov, one or
two strain-map evaluations per product). Arnoldi with modified Gram-Schmidt applied twice, Givens rotations for the
least-squares problem; residuals in the Euclidean norm. Returns at once (no Krylov product) when the initial guess x0
already meets |b - A x0| <= eta |b|. Otherwise stops after kmax products, at the relative residual eta, or at
breakdown: when H[j+1, j] vanishes and the rotated diagonal does not, the Krylov space is invariant and the
least-squares problem is solved exactly; when the rotated diagonal vanishes (singular breakdown), the dimension is
truncated to the last nonsingular one (no back substitution through a zero pivot) and `singular` is set. Returns the
iterate, the number of products of the Krylov loop (the product A x0 not counted), the final and the initial relative
residual (`relres0`, of x0), the square Hessenberg matrix H_k of A on the Krylov space used (before the rotations),
the residual vector b - A x (from the Arnoldi relation, no further product) and `singular`.
"""
function _fd_gmres(Aop, b::Vector{Float64}, x0::Vector{Float64}, kmax::Int, eta::Real)
    m = length(b); bn = norm(b)
    r0 = b .- Aop(x0); beta = norm(r0)
    relres0 = bn > 0 ? beta / bn : 0.0
    (beta == 0 || bn == 0 || kmax == 0 || !isfinite(beta) || relres0 <= eta) &&
        return (; x=copy(x0), iterations=0, relres=relres0, relres0, Hk=zeros(0, 0), resvec=r0, singular=false)
    V = zeros(m, kmax + 1); Hh = zeros(kmax + 1, kmax); Rr = zeros(kmax + 1, kmax)
    cs = zeros(kmax); sn = zeros(kmax); g = zeros(kmax + 1); g[1] = beta
    V[:, 1] = r0 ./ beta
    k = 0; nprod = 0; relres = relres0; singular = false
    for j in 1:kmax
        w = Aop(V[:, j]); nprod = j
        for pass in 1:2, i in 1:j                      # modified Gram-Schmidt, twice
            c = dot(view(V, :, i), w); Hh[i, j] += c; w .-= c .* view(V, :, i)
        end
        Hh[j+1, j] = norm(w)
        Hh[j+1, j] > 0 && (V[:, j+1] = w ./ Hh[j+1, j])
        # previous rotations on the new column, then the rotation that eliminates H[j+1, j]
        Rr[1:j+1, j] = Hh[1:j+1, j]
        for i in 1:j-1
            t = cs[i] * Rr[i, j] + sn[i] * Rr[i+1, j]
            Rr[i+1, j] = -sn[i] * Rr[i, j] + cs[i] * Rr[i+1, j]; Rr[i, j] = t
        end
        colnorm = norm(view(Hh, 1:j+1, j))
        rho = hypot(Rr[j, j], Rr[j+1, j])
        if !(rho > 1e-14 * colnorm) || !isfinite(rho)
            singular = true; break                        # zero pivot: keep dimension j - 1
        end
        cs[j], sn[j] = Rr[j, j] / rho, Rr[j+1, j] / rho
        Rr[j, j] = rho; Rr[j+1, j] = 0.0
        g[j+1] = -sn[j] * g[j]; g[j] = cs[j] * g[j]
        k = j; relres = abs(g[j+1]) / bn
        invariant = Hh[j+1, j] <= 1e-13 * colnorm         # Krylov space invariant: least squares solved exactly
        (relres <= eta || invariant || !isfinite(relres)) && break
    end
    if k == 0
        return (; x=copy(x0), iterations=nprod, relres=relres0, relres0, Hk=zeros(0, 0), resvec=r0, singular)
    end
    y = UpperTriangular(Rr[1:k, 1:k]) \ g[1:k]
    x = x0 .+ V[:, 1:k] * y
    resvec = r0 .- V[:, 1:k+1] * (Hh[1:k+1, 1:k] * y)
    (; x, iterations=nprod, relres=norm(resvec) / bn, relres0, Hk=Hh[1:k, 1:k], resvec, singular)
end

"""
    eql_newton_krylov(F, s0; mask=trues(length(s0)), tol=1e-3, maxnewton=12, krylov=20, eps=1e-2, armijo=1e-4,
                      maxbacktrack=6, F0=nothing, verbose=false, forcing=0.1) -> NamedTuple

Newton-Krylov solution of the equivalent-linear fixed point R(s) = s - F(s) = 0, F the strain map in log effective
strain (e.g. a closure of eql_strain_map; F may return the new log strain as a vector or a NamedTuple with field `s`).
The unknowns are s[mask] (in practice the elements with update weight above zero); the other entries keep their given
values. Converged when max |r| < tol, r = (s - F(s))[mask], i.e. the effective strain of every active element is
reproduced to the relative accuracy tol (maximum norm; GMRES and the line search use the Euclidean norm of r). Every
iterate stays in the box [log(GAMMA_FLOOR), 0] of eql_tunnel (variable = :strain) on the mask; the number of active
entries at the bounds is recorded.

Newton direction: GMRES (no restart, no preconditioner, dimension min(krylov, count(mask))) on A d = -r with the
finite-difference product A v = v - J v, J v = (F(s + h v) - F(s))[mask] / h, h = eps / max|v|: the perturbation h v
has the maximum norm eps in log strain whatever the Euclidean normalisation of v (eps = 0.01 changes the effective
strain of the most perturbed element by 1 %; a Euclidean scaling eps / |v| would perturb each element by about
eps / sqrt(m) on a mesh of m active elements, close to the round-off of the peak-strain extraction). Probes stay in
the box: components whose forward perturbation would leave it are differenced backward (one-sided toward the
interior), J v = J v_f + J v_b with one evaluation per nonempty part (two evaluations only when an entry lies within
eps of a bound); h is halved if some component fits the box in neither direction (only for eps comparable to the
width of the box). The initial guess of GMRES is the Picard step d0 = F(s) - s = -r (the plain update);
`gmres_relres_initial` is its relative residual |J r| / |r| and `gmres_relres` that of the GMRES direction; GMRES takes
no Krylov step when the Picard step already meets the inner tolerance. Inner tolerance: eta = min(forcing,
max(eta_EW, 0.5 tol / max|r|)), eta_EW the Eisenstat-Walker choice 2 with its safeguard (forcing on the first step);
the cap `forcing` takes precedence over the floor 0.5 tol / max|r|, which only avoids solving the last steps beyond the
tolerance.

Step: components of a direction that push an entry at a bound outward are set to zero (projected direction); the
trial points are s(t) = clamp(s + t d), t = 1, 1/2, ..., 2^-maxbacktrack. A trial is accepted at the first t with a
nonzero step and the sufficient decrease phi(t) <= (1 - 2 armijo t) phi and phi(t) < phi, phi = sum(abs2, r) on both
sides (slope-free, so the clamped step is not credited with the slope of d). If no Newton trial passes (or the
projected Newton direction vanishes), the projected Picard direction F(s) - s is tried once with the same test
(`direction` :picard in the history). If neither passes, the trial with the lowest merit among both is taken only if
it is a nonzero step that strictly decreases phi (`linesearch_failed` set in that step); otherwise s is kept and the
iteration stops with status :linesearch_stalled. An uphill or zero step is never taken. A nonfinite GMRES direction
is replaced by the Picard step (`gmres_failed`; the Picard fallback is then not repeated).

Map evaluations per Newton step: at most 2 (krylov + 1) for the products (the product with the Picard guess and the
GMRES iterations; one evaluation per product, two when its probe needs a forward and a backward part) + the trials
(1 + the backtracks, and as many again for the Picard fallback); one more for F(s0) unless `F0` (the value of F at
s0, vector or NamedTuple) is passed and s0 needs no clamping.

`ritz`: approximate eigenvalues of the Jacobian J = dF/ds restricted to the mask, the eigenvalues of I - H_k with H_k
the GMRES Hessenberg matrix of A = I - J of the last Newton step (taken at the point before the last step, not
exactly at the root; Krylov dimension `ritz_dimension`, small when GMRES stopped early, empty with dimension 0 when the
last step took no Krylov step), sorted by modulus. They are Ritz values of a nonnormal operator from finite
differences: an indication of whether the plain iteration is stable at the root (all |lambda| < 1), not a bound on
|(I - J)^-1|; eql_jacobian_arnoldi gives a dedicated estimate.

Returns (; s, converged, status (:converged, :max_newton, :nonfinite, :linesearch_stalled), residual_inf, history
(per Newton step, step 0 the start: residual_inf, residual_2, gmres_iterations, gmres_relres, gmres_relres_initial,
gmres_singular, forcing, direction (:newton, :picard, :none), step_length (accepted t), step_inf (max change of s),
backtracks, linesearch_failed, n_clamped, map_evaluations (cumulative)), newton_steps, map_evaluations, F_s (F at the returned s), last_map_output
(the NamedTuple returned by F at the returned s, nothing when F returns vectors or when F0 was a vector and no step was
taken), ritz, ritz_dimension, linesearch_failed, gmres_failed).
"""
function eql_newton_krylov(F, s0::AbstractVector; mask=trues(length(s0)), tol::Real=1e-3, maxnewton::Int=12,
                           krylov::Int=20, eps::Real=1e-2, armijo::Real=1e-4, maxbacktrack::Int=6, F0=nothing,
                           verbose::Bool=false, forcing::Real=0.1)
    n = length(s0); length(mask) == n || throw(ArgumentError("mask needs one entry per element of s0"))
    idx = findall(mask); m = length(idx)
    m > 0 || throw(ArgumentError("mask selects no unknown"))
    isfinite(tol) && tol > 0 && isfinite(eps) && eps > 0 || throw(ArgumentError("tol and eps must be finite and positive"))
    krylov >= 1 && maxnewton >= 0 && maxbacktrack >= 0 || throw(ArgumentError("krylov >= 1, maxnewton >= 0 and maxbacktrack >= 0 required"))
    0 < forcing < 1 && 0 < armijo < 0.5 || throw(ArgumentError("forcing must lie in (0, 1) and armijo in (0, 0.5)"))
    lo = log(GAMMA_FLOOR); hi = 0.0
    nev = Ref(0)
    evalF(x) = (y = F(x); nev[] += 1; (_map_vector(y), _map_output(y)))
    s = Float64.(collect(s0))
    s[idx] .= clamp.(s[idx], lo, hi)
    fs, out = (F0 !== nothing && s == s0) ? (_map_vector(F0), _map_output(F0)) : evalF(s)
    length(fs) == n || throw(DimensionMismatch("F must return one value per element of s"))
    nclamp(x) = count(v -> v <= lo || v >= hi, view(x, idx))
    r = (s .- fs)[idx]; rinf = maximum(abs, r); r2 = norm(r)
    history = Any[(; step=0, residual_inf=rinf, residual_2=r2, gmres_iterations=0, gmres_relres=NaN, gmres_relres_initial=NaN,
                   gmres_singular=false, forcing=NaN, direction=:none, step_length=0.0, step_inf=0.0, backtracks=0,
                   linesearch_failed=false, n_clamped=nclamp(s), map_evaluations=nev[])]
    verbose && (@printf("  Newton start: max|r| %.3e, |r| %.3e, %d clamped, %d map evaluations\n", rinf, r2, nclamp(s), nev[]); flush(stdout))
    ritz = ComplexF64[]; ritz_dim = 0; ls_failed = false; gm_failed = false
    status = :max_newton; k = 0; eta_prev = forcing; r2_prev = r2
    while true
        all(isfinite, r) || (status = :nonfinite; break)
        rinf < tol && (status = :converged; break)
        k >= maxnewton && (status = :max_newton; break)
        k += 1
        # inner tolerance: Eisenstat-Walker choice 2 with its safeguard, floor 0.5 tol / max|r|, cap `forcing` (cap wins)
        eta = forcing
        if k > 1
            eta = 0.9 * (r2 / r2_prev)^2
            0.9 * eta_prev^2 > 0.1 && (eta = max(eta, 0.9 * eta_prev^2))
        end
        eta = min(forcing, max(eta, 0.5 * tol / rinf))
        sk = s[idx]; xk = s; fk = fs[idx]                    # base point of the finite differences
        Aop = v -> begin
            mv = maximum(abs, v)
            mv == 0 && return zeros(length(v))
            h = eps / mv                                     # perturbation of max norm eps in log strain
            fwd = [lo <= sk[i] + h * v[i] <= hi for i in eachindex(v)]
            bwd = [!fwd[i] && lo <= sk[i] - h * v[i] <= hi for i in eachindex(v)]
            nh = 0
            while !all(fwd .| bwd)                           # some component fits in neither direction: smaller h
                (nh += 1) > 60 && error("no finite-difference probe fits the box")
                h /= 2
                fwd = [lo <= sk[i] + h * v[i] <= hi for i in eachindex(v)]
                bwd = [!fwd[i] && lo <= sk[i] - h * v[i] <= hi for i in eachindex(v)]
            end
            Jv = zeros(length(v))
            if any(fwd)                                      # forward difference of the components that stay inside
                x = copy(xk); x[idx[fwd]] .= sk[fwd] .+ h .* v[fwd]
                fx, _ = evalF(x)
                Jv .+= (fx[idx] .- fk) ./ h
            end
            if any(bwd)                                      # backward difference toward the interior for the others
                x = copy(xk); x[idx[bwd]] .= sk[bwd] .- h .* v[bwd]
                fx, _ = evalF(x)
                Jv .-= (fx[idx] .- fk) ./ h
            end
            v .- Jv
        end
        gm = _fd_gmres(Aop, -r, -r, min(krylov, m), eta)
        d = gm.x
        if !all(isfinite, d)
            gm_failed = true; d = -r                         # Picard step
        end
        newton_is_picard = !all(isfinite, gm.x)
        # Ritz values of the last Newton step only (empty if it took no Krylov step)
        ritz, ritz_dim = (!isempty(gm.Hk) && all(isfinite, gm.Hk)) ?
            (sort(ComplexF64.(eigvals(I - gm.Hk)); by=abs, rev=true), size(gm.Hk, 1)) : (ComplexF64[], 0)
        # projection: no outward component at an active bound
        project = dir -> [(s[i] >= hi && dir[q] > 0 || s[i] <= lo && dir[q] < 0) ? 0.0 : dir[q] for (q, i) in enumerate(idx)]
        # backtracking with the slope-free sufficient decrease on the clamped trials; merit phi = sum(abs2, r) on both sides
        phi = sum(abs2, r)
        linesearch = (dir, tag) -> begin
            best_ = nothing; nb_ = 0
            if any(!iszero, dir)
                for t in 0:maxbacktrack
                    lam = 0.5^t
                    st = copy(s); st[idx] .= clamp.(s[idx] .+ lam .* dir, lo, hi)
                    nb_ = t
                    any(st[idx] .!= s[idx]) || continue      # no-op trial (clamped away): not evaluated, not accepted
                    ft, ot = evalF(st)
                    rt = (st .- ft)[idx]
                    phit = all(isfinite, rt) ? sum(abs2, rt) : Inf
                    trial = (; s=st, fs=ft, out=ot, r=rt, phi=phit, lam, direction=tag)
                    isfinite(phit) && phit < phi && phit <= (1 - 2 * armijo * lam) * phi && return (trial, best_, nb_)
                    # remember only strictly decreasing trials
                    isfinite(phit) && phit < phi && (best_ === nothing || phit < best_.phi) && (best_ = trial)
                end
            end
            (nothing, best_, nb_)
        end
        passed, best, nb = linesearch(project(d), :newton)
        if passed === nothing && !newton_is_picard          # projected Picard direction, once
            pp, bp, nbp = linesearch(project(-r), :picard)
            nb += nbp
            passed = pp
            bp !== nothing && (best === nothing || bp.phi < best.phi) && (best = bp)
        end
        acc = passed !== nothing ? passed : best
        if acc === nothing                                   # no nonzero trial decreased the merit: keep s and stop
            ls_failed = true; status = :linesearch_stalled
            push!(history, (; step=k, residual_inf=rinf, residual_2=r2, gmres_iterations=gm.iterations, gmres_relres=gm.relres,
                            gmres_relres_initial=gm.relres0, gmres_singular=gm.singular, forcing=eta, direction=:none,
                            step_length=0.0, step_inf=0.0, backtracks=nb, linesearch_failed=true, n_clamped=nclamp(s),
                            map_evaluations=nev[]))
            verbose && (@printf("  Newton %d: line search stalled (no nonzero trial decreases |r|), %d map evaluations\n", k, nev[]); flush(stdout))
            break
        end
        passed === nothing && (ls_failed = true)
        step_inf = maximum(abs, acc.s[idx] .- s[idx])
        s, fs, out, r = acc.s, acc.fs, acc.out, acc.r
        r2_prev = r2; eta_prev = eta
        rinf = maximum(abs, r); r2 = norm(r)
        push!(history, (; step=k, residual_inf=rinf, residual_2=r2, gmres_iterations=gm.iterations, gmres_relres=gm.relres,
                        gmres_relres_initial=gm.relres0, gmres_singular=gm.singular, forcing=eta, direction=acc.direction,
                        step_length=acc.lam, step_inf, backtracks=nb, linesearch_failed=passed === nothing, n_clamped=nclamp(s),
                        map_evaluations=nev[]))
        verbose && (@printf("  Newton %d: max|r| %.3e, |r| %.3e; GMRES %d it, relres %.2e (Picard guess %.2e, eta %.1e)%s; %s step %.3g%s, %d clamped, %d map evaluations\n",
                            k, rinf, r2, gm.iterations, gm.relres, gm.relres0, eta, gm.singular ? " singular" : "", acc.direction, acc.lam,
                            passed === nothing ? " (sufficient decrease not met, best decreasing trial)" : "", nclamp(s), nev[]); flush(stdout))
    end
    (; s, converged=status === :converged, status, residual_inf=rinf, history, newton_steps=k, map_evaluations=nev[], F_s=fs,
       last_map_output=out, ritz, ritz_dimension=ritz_dim, linesearch_failed=ls_failed, gmres_failed=gm_failed)
end

"Start vector of a continuation: a vector, or a function without arguments that returns it (evaluated only if used)."
_guess_vector(g) = g isa Function ? Float64.(collect(g())) : Float64.(collect(g))

"""
    eql_continuation(make_map, pgas; s_init=nothing, mask_of, tol=1e-3, min_step=0.005, maxnewton=12, krylov=20,
                     eps=1e-2, verbose=false, forcing=0.1, armijo=1e-4, maxbacktrack=6, on_root=nothing,
                     on_record=nothing, keep_output=false) -> (; records, stopped_at, accepted_pgas, completed)

Continuation of the equivalent-linear fixed point in the input amplitude (PGA [g]) with eql_newton_krylov at each
level. `make_map(pga)` returns (F, s_guess_default, extra): the strain map at that PGA (column, scaled spectrum and
weights are the caller's), a start vector (or a function without arguments returning it, evaluated only when it is
used) and any value passed back in the record; `mask_of(pga)` the active elements. The PGAs (finite, consecutive ones
distinct) are taken in the given order. Start of each level: the secant predictor of the last two accepted roots,
s1 + (p - p1) / (p1 - p0) (s1 - s0), or the last root, or (first level) `s_init` if given, else s_guess_default.
If an attempt fails (Newton not converged, or an exception in make_map, mask_of, the start, the map or on_root, which
is caught and recorded as `error`), the step from the last accepted PGA is halved (intermediate levels inserted,
after which the target is tried again); when the halved step would be below `min_step` (with a relative round-off
allowance of 1e-9), when the midpoint is not finite or not strictly between the two PGAs (rounding), or when the first
level fails, the continuation stops and `stopped_at` is the PGA that failed.
An InterruptException is not caught.
`on_root(pga, newton_result, extra)` (optional) is called at every accepted root, its value stored as `summary` (e.g.
peak forces from newton_result.last_map_output without a further solve); `on_record(record, records)` (optional) after
every attempt (e.g. to save the results so far). Every attempt gives a record (; pga, target (whether pga is one of
`pgas`), converged, status (that of Newton, or :error), error (the exception text or nothing), start (:default, :last,
:secant), s_start (the start vector before clamping), s, residual_inf, history, ritz, ritz_dimension, newton_steps
(-1 when unknown after an exception), map_evaluations (calls to the map counted by the attempt, also when it ended in
an exception), linesearch_failed, seconds, extra, summary, map_output (the map output at the root when keep_output,
else nothing)).
"""
function eql_continuation(make_map, pgas; s_init=nothing, mask_of, tol::Real=1e-3, min_step::Real=0.005, maxnewton::Int=12,
                          krylov::Int=20, eps::Real=1e-2, verbose::Bool=false, forcing::Real=0.1, armijo::Real=1e-4,
                          maxbacktrack::Int=6, on_root=nothing, on_record=nothing, keep_output::Bool=false)
    targets = Float64.(collect(pgas))
    isempty(targets) && throw(ArgumentError("pgas is empty"))
    all(isfinite, targets) || throw(ArgumentError("every PGA must be finite"))
    all(!iszero, diff(targets)) || throw(ArgumentError("consecutive PGAs must differ"))
    min_step > 0 && isfinite(min_step) || throw(ArgumentError("min_step must be positive and finite"))
    records = Any[]; acc_p = Float64[]; acc_s = Vector{Float64}[]
    stopped_at = nothing
    i = 1; p = targets[1]
    while i <= length(targets)
        verbose && (@printf("Continuation: PGA %.5g g\n", p); flush(stdout))
        t0 = time()
        start = :none; s0 = nothing; extra = nothing; nk = nothing; summary = nothing; err = nothing
        nmap = Ref(0)                                        # map evaluations of this attempt (kept on exceptions)
        try
            F0map, sguess, extra = make_map(p)
            F = sv -> (nmap[] += 1; F0map(sv))
            mask = mask_of(p)
            if length(acc_s) >= 2 && acc_p[end] != acc_p[end-1]   # (guard redundant: accepted levels are distinct)
                p0, p1 = acc_p[end-1], acc_p[end]
                start = :secant; s0 = acc_s[end] .+ ((p - p1) / (p1 - p0)) .* (acc_s[end] .- acc_s[end-1])
            elseif length(acc_s) >= 1
                start = :last; s0 = copy(acc_s[end])
            else
                start = :default; s0 = s_init !== nothing ? Float64.(collect(s_init)) : _guess_vector(sguess)
            end
            nk = eql_newton_krylov(F, s0; mask, tol, maxnewton, krylov, eps, armijo, maxbacktrack, verbose, forcing)
            nk.converged && on_root !== nothing && (summary = on_root(p, nk, extra))
        catch e
            e isa InterruptException && rethrow()
            err = sprint(showerror, e)
            verbose && (@printf("Continuation: PGA %.5g g, error: %s\n", p, first(err, 2000)); flush(stdout))
        end
        ok = err === nothing && nk.converged
        rec = (; pga=p, target=(p == targets[i]), converged=ok, status=err === nothing ? nk.status : :error, error=err, start,
               s_start=s0, s=nk === nothing ? nothing : nk.s, residual_inf=nk === nothing ? NaN : nk.residual_inf,
               history=nk === nothing ? Any[] : nk.history, ritz=nk === nothing ? ComplexF64[] : nk.ritz,
               ritz_dimension=nk === nothing ? 0 : nk.ritz_dimension, newton_steps=nk === nothing ? -1 : nk.newton_steps,
               map_evaluations=nmap[], linesearch_failed=nk === nothing ? false : nk.linesearch_failed,
               seconds=time() - t0, extra, summary=ok ? summary : nothing,
               map_output=(keep_output && nk !== nothing) ? nk.last_map_output : nothing)
        push!(records, rec)
        verbose && (@printf("Continuation: PGA %.5g g %s (%s), max|r| %.3e, %d Newton steps, %d map evaluations (%.0f s)\n", p,
                            ok ? "converged" : "FAILED", rec.status, rec.residual_inf, rec.newton_steps, rec.map_evaluations,
                            time() - t0); flush(stdout))
        if ok
            push!(acc_p, p); push!(acc_s, copy(nk.s))
        end
        on_record !== nothing && on_record(rec, records)
        if ok
            p == targets[i] && (i += 1)
            i <= length(targets) && (p = targets[i])
        else
            if isempty(acc_p)
                stopped_at = p; break
            end
            step = (p - acc_p[end]) / 2
            if abs(step) < min_step * (1 - 1e-9)
                stopped_at = p; break
            end
            pm = acc_p[end] + step
            # retry only at a finite midpoint strictly between the last accepted PGA and the failed one
            if !(isfinite(pm) && min(acc_p[end], p) < pm < max(acc_p[end], p))
                stopped_at = p; break
            end
            p = pm
        end
    end
    (; records, stopped_at, accepted_pgas=acc_p, completed=stopped_at === nothing)
end
