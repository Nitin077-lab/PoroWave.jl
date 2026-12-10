# Checks of a model before it is solved (work package 3 of planning/ROBUST_SOLVER_PLAN_20261113.md).
#
# The solver accepts any mesh; a mesh that is too coarse for the waves of the problem still gives a solution with a
# small algebraic residual. `check_model` measures what the residual cannot show:
#   1. elements per wavelength of the shear wave and of the fast compressional wave in every physical element;
#   2. thickness of the first cell at hydraulic boundaries against the decay length of the slow wave (the drainage
#      layer in which the pore pressure adjusts to the boundary);
#   3. attenuation of every propagating wave across the absorbing boundary zone, and its discrete resolution there.
# The wavenumbers are computed here from the u-w form of Biot's equations (independent of the mode routines of
# incident.jl, against which gate G75 compares them), for Biot, equivalent-linear Biot and single-phase materials.

"""
    wave_numbers(m, omega) -> (; kp1, kp2, ks)

Complex wavenumbers (Re > 0, Im >= 0, time factor e^{-i omega t}) of the fast compressional, slow compressional and
shear waves of material `m` at angular frequency `omega`. `kp2 === nothing` for single-phase and pressure-free
materials. For incompressible constituents (invM = 0) the fast wave has infinite speed and `kp1 = 0`.
"""
function wave_numbers(m, omega)
    w = Float64(omega); w > 0 || throw(ArgumentError("wave_numbers needs omega > 0"))
    root(z) = (k = sqrt(complex(z)); real(k) < 0 || (real(k) == 0 && imag(k) < 0) ? -k : k)
    m isa UWQ8 && (m = m.b)
    m isa ElasticQ8R && (m = m.e)
    if m isa Elastic
        return (; kp1=root(w^2 * m.rho / (lame(m) + 2m.G)), kp2=nothing, ks=root(w^2 * m.rho / m.G))
    end
    b = m isa DampedBiot ? m.b : m
    (b isa Biot || b isa EQBiot) || throw(ArgumentError("wave_numbers: unsupported material $(typeof(m))"))
    d = lame(b) + 2b.G; rho = density(b); rf = b.rho_f; n = b.n
    mt = (relative_inertia(b) ? b.tau * rf / n : 0.0) + im * drag(b, w) / (w * n^2)     # -grad p = -w^2 (rho_f u + mt w_rel)
    ks = root(w^2 * (rho - rf^2 / mt) / b.G)
    pressure_free(b) && return (; kp1=root(w^2 * (rho - rf^2 / mt) / d), kp2=nothing, ks)
    iM = b.invM; al = b.alpha
    # (H M - C^2) kappa^2 - w^2 (H mt + M rho - 2 C rho_f) kappa + w^4 (rho mt - rho_f^2) = 0, divided by M
    qa = d; qb = -w^2 * (d * iM * mt + al^2 * mt + rho - 2al * rf); qc = w^4 * (rho * mt - rf^2) * iM
    sq = sqrt(qb^2 - 4qa * qc); q = abs(qb + sq) >= abs(qb - sq) ? -(qb + sq) / 2 : -(qb - sq) / 2
    kap = sort([q / qa, q == 0 ? 0.0im : qc / q]; by=abs)
    (; kp1=root(kap[1]), kp2=root(kap[2]), ks)
end

struct ModelCheckError <: Exception
    findings::Vector{Any}
end
Base.showerror(io::IO, e::ModelCheckError) = print(io, "ModelCheckError: ", join((f.message for f in e.findings if f.level === :warning), "; "))

"Longest side of element e (chords between the corner nodes)."
function element_size(mesh::Mesh, e::Int)
    h = 0.0
    for i in 1:4
        a = mesh.E[i, e]; b = mesh.E[mod1(i + 1, 4), e]
        h = max(h, hypot(mesh.X[1, a] - mesh.X[1, b], mesh.X[2, a] - mesh.X[2, b]))
    end
    h
end

"Distance between the midside nodes of edge i and of the opposite edge of element e (cell thickness across edge i)."
function cell_thickness(mesh::Mesh, e::Int, i::Int)
    m1 = edge_nodes(mesh, e, i)[3]; m2 = edge_nodes(mesh, e, mod1(i + 2, 4))[3]
    hypot(mesh.X[1, m1] - mesh.X[1, m2], mesh.X[2, m1] - mesh.X[2, m2])
end

"""
    check_model(mesh, mats, omega; pml=nothing, hydraulics=Dict(), per_wavelength=5, per_decay=1,
                min_attenuation=log(100), pml_per_wavelength=1, action=:report)

Resolution and truncation checks of a frequency-domain model. `mats[mesh.mat[e]]` is the material of element e.
`hydraulics` maps node sets (e.g. `:wall`, `:surface`) to their hydraulic condition (`:sealed`, `:drained`, `:leaky`).

Criteria (quadratic elements):
- shear and fast compressional waves: at least `per_wavelength` elements per wavelength in every element outside
  the boundary zone (warning below it);
- drainage layer: the first cell at a hydraulic boundary is at most the decay length 1/Im(k_slow) divided by
  `per_decay`. Free-draining and leaky boundaries: warning (the pore pressure at the boundary is then not resolved).
  Impermeable boundaries: note (the layer is weak there);
- contacts of saturated materials of different properties (layered ground): the cells on both sides against the
  decay length, reported as a note with the number of unresolved contacts (`interfaces`);
- boundary zone: one-way attenuation of every propagating wave of at least `min_attenuation` nepers (warning), and
  a complex phase advance |k s| h of at most 2 pi / `pml_per_wavelength` per element wherever the wave still has more
  than exp(-`min_attenuation`) of its amplitude (warning), when the mesh records the number of elements across the
  zone (`mesh.info[:Npml]`). The limit of one stretched wavelength per element is measured
  (scripts/checks/calib_pml.jl, 13 Nov 2026: lined tunnel, vertical SV at 0.7, 3 and 8 Hz and P at 3 Hz, design
  attenuation 10, order 2): when it is met the error of the wall stresses and liner forces from the zone stayed
  below 0.02 %; 25 % above it the error reached 0.5 %, and 6 % with three elements.

`action = :report` returns the report; `:warn` also prints every warning; `:error` throws `ModelCheckError` when a
warning is present. The report is `(; ok, findings, resolution, drainage, boundary_zone)`; `findings` is a vector of
`(; level, check, message)` with level `:warning` or `:note`. The checks do not change the model or the solution.
"""
function check_model(mesh::Mesh, mats, omega; pml=nothing, hydraulics=Dict{Symbol,Symbol}(), per_wavelength::Real=5,
                     per_decay::Real=1, min_attenuation::Real=log(100), pml_per_wavelength::Real=1, action::Symbol=:report)
    action in (:report, :warn, :error) || throw(ArgumentError("action must be :report, :warn or :error"))
    per_wavelength > 0 && per_decay > 0 && min_attenuation > 0 && pml_per_wavelength > 0 || throw(ArgumentError("check thresholds must be positive"))
    findings = Any[]
    note!(level, check, message) = push!(findings, (; level, check, message))
    ne = size(mesh.E, 2)
    cache = IdDict{Any,Any}()
    waves(m) = get!(() -> wave_numbers(m, omega), cache, m)

    # ---- 1. elements per wavelength outside the boundary zone
    worst = Dict{Symbol,Any}(:shear => (; n=Inf, element=0, wavelength=NaN, h=NaN), :fast => (; n=Inf, element=0, wavelength=NaN, h=NaN))
    nbelow = Dict(:shear => 0, :fast => 0)
    for e in 1:ne
        mesh.region[e] === :pml && continue
        m = mats[mesh.mat[e]]; m === nothing && continue
        k = waves(m); h = element_size(mesh, e)
        for (name, kk) in ((:shear, k.ks), (:fast, k.kp1))
            real(kk) > 0 || continue
            lam = 2pi / real(kk); n = lam / h
            n < per_wavelength && (nbelow[name] += 1)
            n < worst[name].n && (worst[name] = (; n, element=e, wavelength=lam, h))
        end
    end
    for (name, label) in ((:shear, "shear wave"), (:fast, "fast compressional wave"))
        nbelow[name] > 0 && note!(:warning, :resolution,
            @sprintf("%s: %d elements have fewer than %g elements per wavelength (worst %.2f: wavelength %.3g m, element size %.3g m, element %d)",
                     label, nbelow[name], per_wavelength, worst[name].n, worst[name].wavelength, worst[name].h, worst[name].element))
    end
    resolution = (; shear=worst[:shear], fast=worst[:fast], per_wavelength=Float64(per_wavelength),
                    elements_below=(; shear=nbelow[:shear], fast=nbelow[:fast]))

    # ---- 2. drainage layer at hydraulic boundaries
    drainage = Any[]
    for (set, cond) in hydraulics
        haskey(mesh.sets, set) && !isempty(mesh.sets[set]) || continue
        cond in (:sealed, :drained, :leaky) || throw(ArgumentError("Unknown hydraulic condition $cond on $set"))
        worstratio = 0.0; row = nothing
        for (e, i) in edge_elements(mesh, set)
            m = mats[mesh.mat[e]]; m === nothing && continue
            k = waves(m); k.kp2 === nothing && continue
            imag(k.kp2) > 0 || continue
            ell = 1 / imag(k.kp2); t = cell_thickness(mesh, e, i); r = t * per_decay / ell
            r > worstratio && (worstratio = r; row = (; set, condition=cond, element=e, first_cell=t, decay_length=ell,
                                                       slow_wavelength=2pi / real(k.kp2), ratio=r))
        end
        row === nothing && continue
        push!(drainage, row)
        if row.ratio > 1
            draining = cond !== :sealed
            note!(draining ? :warning : :note, :drainage,
                  @sprintf("%s (%s): first cell %.3g m against a slow-wave decay length of %.3g m; %s", set,
                           draining ? "free-draining" : "impermeable", row.first_cell, row.decay_length,
                           draining ? "the pore pressure next to the boundary is not resolved" :
                                      "the weak drainage layer at this boundary is not resolved"))
        end
    end

    # ---- 2b. drainage layers at contacts of saturated materials of different properties (layered ground)
    interfaces = (; count=0, unresolved=0, worst=nothing)
    let count = 0, unresolved = 0, worstratio = 0.0, row = nothing
        for (_, owners) in edge_table(mesh.E)
            length(owners) == 2 || continue
            (e1, i1), (e2, i2) = owners
            (mesh.region[e1] === :pml || mesh.region[e2] === :pml) && continue
            m1 = mats[mesh.mat[e1]]; m2 = mats[mesh.mat[e2]]
            (m1 === nothing || m2 === nothing || m1 === m2) && continue
            k1 = waves(m1); k2 = waves(m2)
            (k1.kp2 === nothing || k2.kp2 === nothing) && continue
            count += 1; bad = false
            for (e, i, k) in ((e1, i1, k1), (e2, i2, k2))
                imag(k.kp2) > 0 || continue
                ell = 1 / imag(k.kp2); t = cell_thickness(mesh, e, i); r = t * per_decay / ell
                r > 1 && (bad = true)
                r > worstratio && (worstratio = r; row = (; element=e, first_cell=t, decay_length=ell, ratio=r))
            end
            bad && (unresolved += 1)
        end
        interfaces = (; count, unresolved, worst=row)
        unresolved > 0 && note!(:note, :drainage,
            @sprintf("%d of %d element contacts between saturated materials of different properties: cell %.3g m against a slow-wave decay length of %.3g m; the pore pressure generated at these contacts is not resolved",
                     unresolved, count, row.first_cell, row.decay_length))
    end

    # ---- 3. boundary zone
    boundary_zone = nothing
    ip = findfirst(==(:pml), mesh.region)
    if pml isa PML && ip !== nothing
        m = mats[mesh.mat[ip]]; k = waves(m)
        ks = ComplexF64[kk for kk in (k.kp1, k.ks) if real(kk) > 0]
        # the slow wave counts as propagating when it loses less than one neper per wavelength / (2 pi)
        k.kp2 !== nothing && imag(k.kp2) < real(k.kp2) / 2 && push!(ks, k.kp2)
        rows = Any[]
        # Complex phase advance |k s(d)| h of one element of N equal elements, evaluated only where the wave still has
        # more than exp(-min_attenuation) of its amplitude (deeper elements carry a wave that is already absorbed).
        # multiaxial layer (ratio p > 0): in a corner the stretch of either direction reaches 1 + (1 + p) beta; the
        # phase advance uses that bound (p = 0: the classical value, unchanged)
        bres = (1 + pml.ratio) * pml.beta
        function phase(N, L)
            worstp = 0.0
            for kk in ks, jel in 1:N
                t0 = (jel - 1) / N; t1 = jel / N
                imag(kk * L * (t0 + pml.beta * t0^(pml.m + 1) / (pml.m + 1))) >= min_attenuation && continue
                worstp = max(worstp, abs(kk * (1 + bres * t1^pml.m)) * L / N)
            end
            worstp
        end
        limit = 2pi / pml_per_wavelength
        for (axis, L) in ((:x, pml.Lx), (:y, pml.Ly))
            att = [imag(kk * L * (1 + pml.beta / (pml.m + 1))) for kk in ks]
            N = get(mesh.info, :Npml, nothing); known = N isa Integer && N > 0
            ph = known ? phase(N, L) : NaN
            need = 0
            if known && ph > limit
                need = N
                while phase(need, L) > limit && need < 100_000
                    need += 1
                end
            end
            push!(rows, (; axis, thickness=L, attenuation=minimum(att), phase_per_element=ph, phase_limit=limit,
                           required_layers=need, layers=known ? N : 0))
            minimum(att) < min_attenuation && note!(:warning, :boundary_zone,
                @sprintf("boundary zone (%s): one-way attenuation %.2f nepers, below %.2f; reflected waves return to the model", axis, minimum(att), min_attenuation))
            known && ph > limit && note!(:warning, :boundary_zone,
                @sprintf("boundary zone (%s): %d elements across the zone, about %d needed (phase advance %.2f rad per element where the wave is not yet absorbed, limit %.2f)", axis, N, need, ph, limit))
        end
        # transverse stretch of a multiaxial layer: along a side strip the vertical stretch reaches 1 + p beta at the
        # outer edge and acts on the row height there (and the horizontal stretch of the bottom strip on the column
        # width). Recorded as the phase advance |k (1 + p beta)| h over the largest element extent of the layer; a
        # note only: it bounds the advance of a wave travelling along the strip, which the layer itself attenuates.
        transverse = nothing
        if pml.ratio > 0
            hmaxz = 0.0
            for e in axes(mesh.E, 2)
                mesh.region[e] === :pml || continue
                xs = mesh.X[1, view(mesh.E, :, e)]; ys = mesh.X[2, view(mesh.E, :, e)]
                hmaxz = max(hmaxz, maximum(xs) - minimum(xs), maximum(ys) - minimum(ys))
            end
            tph = maximum(abs(kk * (1 + pml.ratio * pml.beta)) for kk in ks) * hmaxz
            transverse = (; ratio=pml.ratio, element_extent=hmaxz, phase_per_element=tph, phase_limit=limit)
            tph > limit && note!(:note, :boundary_zone,
                @sprintf("multiaxial boundary zone (ratio %.2g): transverse phase advance up to %.2f rad per element (limit %.2f) for a wave travelling along the zone; check the result with more element layers", pml.ratio, tph, limit))
        end
        boundary_zone = (; rows, waves=length(ks), min_attenuation=Float64(min_attenuation), transverse)
    elseif ip !== nothing
        note!(:note, :boundary_zone, "the mesh has a boundary zone but no PML stretch was given; it was not checked")
    end

    warnings = [f for f in findings if f.level === :warning]
    report = (; ok=isempty(warnings), findings, resolution, drainage, interfaces, boundary_zone, omega=Float64(omega))
    if action === :warn
        for f in warnings
            @warn "PoroWave model check: " * f.message
        end
    elseif action === :error && !isempty(warnings)
        throw(ModelCheckError(findings))
    end
    report
end

"Model checks of a frequency model of the earthquake path at `omega` (see `check_model`)."
function check_model(md::FDModel, omega; hydraulics=Dict{Symbol,Symbol}(), kw...)
    check_model(md.meq, md.emats, omega; pml=fd_pml(md, omega), hydraulics, kw...)
end
