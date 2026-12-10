# Application comparison with standard engineering practice (protocol addendum 8; no acceptance criterion).
# Same shallow lined tunnel (H/R = 2), sand, El Centro NS scaled to 0.1 g and 0.4 g (outcrop at the base of the 20 m
# column), rows of B_rows.json, level CMP_LEVEL (default 0).
#   julia compare_practice.jl std        : STANDARD. Total-stress EQL column (undrained limit, kD = 1e-8: the SHAKE
#       equivalent, B(b)); its strain-compatible G, xi held fixed in a 2-D model (no 2-D iteration), in
#       (a) undrained single-phase conditions: Biot with kD = 1e-7 m/s, impermeable surface and lining (locked fluid,
#           nu_u, rho_sat), and (b) drained conditions: pressure-free skeleton (M = 0, nu' = 0.3, no pore pressure),
#           kD = 1e-5 (fluid moves with the skeleton, rho_sat).
#   julia compare_practice.jl full:<kD>:<wall> : FULL. Saturated Biot EQL with partial drainage (column of that kD,
#       2-D iteration with the zone of addendum 7), lining <wall> = impermeable or free_draining.
#   CMP_ZONE = ramp:<b0>:<bt> (default ramp:2:2, addendum 7): FULL update weight 0 within b0 [m] of the DRM sides and
#       base, cosine ramp to 1 over the next bt [m]. Non-default zones add the zone tag to the output name (addendum 9).
#   CMP_BOX = <a>:<d> (levels.jl): enlarged DRM box, half-width a and depth d [m] (addendum 10); tag _box_<a>_<d>.
#   EQL_RELAX (default 1): under-relaxation of the FULL 2-D update (eql_tunnel keyword relax); tag _relax_<value>.
#   EQL_MAXIT (default 20): maximum number of 2-D iterations.
#   EQL_DIAG (default empty): if set (e.g. _diag), also save the element centroids, the final G/Gmax, the G/Gmax of the
#       last three iterations and the history of max dG/G; the value is appended to the output name.
# Outputs per case and PGA: peak N, M (lining), peak diameter change dD (inner lining surface, over theta and t),
# peak excess pore pressure at the wall and on the ring r = 1.25 R (dynamic part; the hydrostatic pressure is
# 19.6 / 39.2 / 58.8 kPa at crown / springline / invert).
include(joinpath(@__DIR__, "common.jl"))
include(joinpath(@__DIR__, "levels.jl"))
const NFFT = 4096; const MW = 6.9
# Revision R1 (Dec 2026): EQL_RG overrides the effective-strain ratio (default strain_ratio(MW)); tag _rg<value>
const RG = haskey(ENV, "EQL_RG") ? parse(Float64, ENV["EQL_RG"]) : P.strain_ratio(MW)
# EQL_TOL (revision R1; default 0.02): convergence tolerance of the 2-D update (largest relative change of G and xi); tag _tol
const EQLTOL = parse(Float64, get(ENV, "EQL_TOL", "0.02"))
# Revision R1: CMP_NOLOCAL=1 -> FULL Biot (same kD, hydraulics) with the strain-compatible properties of the coupled
# 1-D column held fixed in the 2-D model (no 2-D update); separates coupling from local softening. Tag _nolocal
const NOLOCAL = get(ENV, "CMP_NOLOCAL", "0") == "1"
# Revision R1: EQL_GAMMA = mohr (default) | xy | octahedral: 2-D strain measure of the update (tags _gxy, _goct)
const GAMMA = Symbol(get(ENV, "EQL_GAMMA", "mohr"))
# Revision R1: EQL_GMAX = <m> (default none): stress-dependent small-strain modulus above the tunnel axis,
# Gmax(z) = G0 (max(z, 0.5 m) / H0)^m for z < H0 and G0 below (G0 = 60 MPa at and below the axis); tag _gmax<m>
const GMAXM = haskey(ENV, "EQL_GMAX") ? parse(Float64, ENV["EQL_GMAX"]) : 0.0
# EQL_GMAX_REF = reference depth [m] where Gmax = G0 (default H0, the tunnel axis); EQL_GMAX_BELOW = constant (default:
# G0 below the reference depth) | power (profile over the whole column); non-default values tag _gref<z>, _gfull
const GMAX_REF = parse(Float64, get(ENV, "EQL_GMAX_REF", string(H0)))
const GMAX_BELOW = Symbol(get(ENV, "EQL_GMAX_BELOW", "constant"))
gmaxf(z) = P.gmax_factor(z; zref=GMAX_REF, m=GMAXM, zmin=0.5, below=GMAX_BELOW)
const FB0 = vcat(collect(0.05:0.05:3.0), collect(3.1:0.1:8.0))
# EQL_FB_REFINE = k (default 1): k - 1 equally spaced frequencies added in every interval of the solved grid (tag _fbr<k>)
const FBR = parse(Int, get(ENV, "EQL_FB_REFINE", "1"))
const FB = FBR == 1 ? FB0 : vcat([collect(range(FB0[i], FB0[i+1]; length=FBR + 1))[1:end-1] for i in 1:length(FB0)-1]..., FB0[end])
const LEVEL = parse(Int, get(ENV, "CMP_LEVEL", "0"))
const ZONE_SPEC = get(ENV, "CMP_ZONE", "ramp:2:2")
const ZONE = let p = split(ZONE_SPEC, ":")
    p[1] == "ramp" && length(p) == 3 || error("CMP_ZONE must be ramp:<b0>:<bt>")
    (b0=parse(Float64, p[2]), bt=parse(Float64, p[3]))
end
const ZTAG = ZONE == (b0=2.0, bt=2.0) ? "" : "_ramp_" * join([replace(string(x), r"\.0$" => "") for x in (ZONE.b0, ZONE.bt)], "_")
# CMP_SURF = <z0>:<zt> (revision R1; default 0:0 = none): surface zone of the update, weight 0 above depth z0 [m], cosine
# ramp to 1 at z0 + zt (the near-surface soil keeps the strain-compatible properties of the free-field column); tag _surf_
const SURF = let p = parse.(Float64, split(get(ENV, "CMP_SURF", "0:0"), ":")); (z0=p[1], zt=p[2]) end
# CMP_RADIAL = <r0>:<rt> (revision R1; default none): full update within r0 [m] of the centre of the opening, cosine
# ramp to 0 at r0 + rt [m]; tag _rad_
const RADZ = let v = get(ENV, "CMP_RADIAL", ""); isempty(v) ? (r0=Inf, rt=0.0) : (p = parse.(Float64, split(v, ":")); (r0=p[1], rt=p[2])) end
const RTAGZ = isfinite(RADZ.r0) ? "_rad_" * join([replace(replace(string(x), r"\.0$" => ""), "." => "p") for x in (RADZ.r0, RADZ.rt)], "_") : ""
const STAG = RTAGZ * (SURF == (z0=0.0, zt=0.0) ? "" : "_surf_" * join([replace(replace(string(x), r"\.0$" => ""), "." => "p") for x in (SURF.z0, SURF.zt)], "_"))
const BTAG = (isempty(get(ENV, "CMP_BOX", "")) ? "" : "_box_" * replace(ENV["CMP_BOX"], ":" => "_")) *
             (isempty(get(ENV, "CMP_PML", "")) ? "" : "_pml_" * replace(replace(ENV["CMP_PML"], ":" => "_"), "." => "p"))
const RELAX = parse(Float64, get(ENV, "EQL_RELAX", "1"))
const RTAG = RELAX == 1 ? "" : "_relax_" * replace(get(ENV, "EQL_RELAX", "1"), "." => "p")
const MAXIT = parse(Int, get(ENV, "EQL_MAXIT", "20"))
const DTAG = (EQLTOL == 0.02 ? "" : "_tol" * replace(string(EQLTOL), "." => "p")) * get(ENV, "EQL_DIAG", "") * (NOLOCAL ? "_nolocal" : "") * (haskey(ENV, "EQL_RG") ? "_rg" * replace(ENV["EQL_RG"], "." => "p") : "") *
             (GAMMA === :xy ? "_gxy" : GAMMA === :octahedral ? "_goct" : "") * (GMAXM > 0 ? "_gmax" * replace(string(GMAXM), "." => "p") * (haskey(ENV, "EQL_GMAX_REF") ? "_gref" * replace(ENV["EQL_GMAX_REF"], "." => "p") : "") * (get(ENV, "EQL_GMAX_BELOW", "constant") == "power" ? "_gfull" : "") : "")
# Plan Phase 2 (11 Nov 2026): EQL_AVERAGE = element (default) | patch; EQL_ANDERSON = depth (default 0 = off);
# EQL_MEASURE = max (default) | weighted. Non-default values add _avg_patch, _and<m>, _wrms to the output name.
const AVG = Symbol(get(ENV, "EQL_AVERAGE", "element")); const AVGL = parse(Float64, get(ENV, "EQL_AVG_LENGTH", "0")); const AND = parse(Int, get(ENV, "EQL_ANDERSON", "0"))
const MEAS = Symbol(get(ENV, "EQL_MEASURE", "max"))
# Plan Phase 2b (11 Nov 2026): EQL_VARIABLE = props (default) | strain (log-strain iteration); EQL_CONT = comma list of
# intermediate PGAs [g] (e.g. 0.2,0.3): the strongest target starts from the converged state of the previous target and
# passes through these levels (load continuation). Tags _var_strain, _cont_<list>.
const VAR = Symbol(get(ENV, "EQL_VARIABLE", "props"))
const CONT = isempty(get(ENV, "EQL_CONT", "")) ? Float64[] : parse.(Float64, split(ENV["EQL_CONT"], ","))
const PTAG = (FBR == 1 ? "" : "_fbr$(FBR)") * (AVG === :patch ? "_avg_patch" : AVG === :length ? "_avg_len" * replace(string(AVGL), "." => "p") : "") * (AND > 0 ? "_and$(AND)" : "") * (MEAS === :weighted ? "_wrms" : "") *
             (VAR === :strain ? "_var_strain" : "") * (isempty(CONT) ? "" : "_cont_" * join(replace.(string.(CONT), "." => "p"), "_"))
"Hydraulic boundary labels of the case names -> solver keys."
const WALL = Dict("impermeable" => IMPERMEABLE, "free_draining" => FREE_DRAINING)
args = split(isempty(ARGS) ? "std" : ARGS[1], ":")
rec = elcentro()
spec0 = P.record_spectrum(rec.acc, rec.dt; N=NFFT)
pga_proc = maximum(abs, processed_record(rec.acc, rec.dt; N=NFFT))
scaled(target_g) = P.RecordSpectrum(spec0.dt, spec0.N, spec0.nt, spec0.f, spec0.X .* (target_g * 9.80665 / pga_proc))
curve_at0(m, z) = DarendeliCurves(; sigma_m=max(P.geostatic_mean_stress(m, z), SIGMA_FLOOR))   # SIGMA_FLOOR = 0 by default (common.jl)
curve_at(m, z) = GMAXM == 0 ? curve_at0(m, z) : P.GmaxScaled(curve_at0(m, z), gmaxf(z))
# CMP_PGA (default "0.1,0.4"): target PGAs of the run, e.g. "0.1" (review, Nov 2026); non-default lists tag the name
const PGAS = parse.(Float64, split(get(ENV, "CMP_PGA", "0.1,0.4"), ","))
const GTAG = PGAS == [0.1, 0.4] ? "" : "_pga" * join(replace.(string.(PGAS), "." => "p"), "_")
pressure_free_sand(kD) = (s = eql_sand(kD=kD); Biot(s.G, s.nu, s.n, s.rho_s, s.rho_f, s.alpha, Inf, kD, s.g, s.tau, s.inertia))

@everywhere function _cmp_row(md, incfun, f, dofs, strains, mbe)
    fb = PoroWave.FD_FALLBACKS[]
    w = 2pi * f; inc = incfun(w)
    x = PoroWave.fd_solve(md, w, inc; max_backward_error=mbe)
    (vcat(PoroWave.fd_observe(md, x, inc; strains), x[dofs]), PoroWave.FD_FALLBACKS[] - fb)
end
"Sweep returning [fd_observe (strains) ; raw x at dofs] per frequency (extra columns after the observation layout);
the solver fallbacks of the workers are added to FD_FALLBACKS (revision R1: before, those of the workers were lost)."
function sweep(md, freqs, incfun, dofs; strains)
    mbe = P.FD_MAX_BACKWARD_ERROR[]
    res = nprocs() == 1 ? [_cmp_row(md, incfun, f, dofs, strains, mbe) for f in freqs] :
          pmap(f -> _cmp_row(md, incfun, f, dofs, strains, mbe), CachingPool(workers()), freqs)
    nprocs() == 1 || (P.FD_FALLBACKS[] += sum(last, res))
    permutedims(reduce(hcat, first.(res)))
end
"Realized first radial spacing of the soil next to the opening wall [m]: smallest positive radial distance between the
wall nodes of the soil and the next soil nodes outward (the mesh spacing actually built, not the requested cap)."
function wall_first_spacing(md)
    yc = md.mesh.info[:yc]; xc = get(md.mesh.info, :xc, 0.0)
    nodes = unique(vec(md.mesh.E[:, md.soil_int]))
    r = sort(unique(round.([hypot(md.mesh.X[1, k] - xc, md.mesh.X[2, k] - yc) for k in nodes]; digits=9)))
    length(r) >= 2 ? r[2] - r[1] : NaN
end

"Extra observation dofs: Ux, Uy of the inner lining nodes and p at soil corner nodes nearest to the ring r = 1.25 R."
function extra_dofs(md)
    mesh = md.mesh; yc = -H0
    li = mesh.sets[:liner_inner]
    th = [atan(mesh.X[2, k] - yc, mesh.X[1, k]) for k in li]
    o = sortperm(th); li = li[o]; th = th[o]
    nh = length(li) ÷ 2
    iseven(length(li)) && all(abs(abs(th[j+nh] - th[j]) - pi) < 1e-9 for j in 1:nh) || error("Inner lining nodes are not diametrically paired")
    pn = [k for k in axes(mesh.X, 2) if md.dm.P[k] > 0]
    ring = isempty(pn) ? Int[] : unique([pn[argmin([hypot(mesh.X[1, k] - 1.25R0 * cos(a), mesh.X[2, k] - yc - 1.25R0 * sin(a)) for k in pn])] for a in range(0, 2pi; length=33)[1:32]])
    dofs = vcat([md.dm.U[1, k] for k in li], [md.dm.U[2, k] for k in li], [md.dm.P[k] for k in ring])
    (; dofs, li, th, nh, ring, nli=length(li))
end

"Peaks over theta and t: N, M (lining), p (wall), dD (inner diameter change), p on the ring r = 1.25 R."
function peaks(md, H, ex, sp, ps)
    lay = P.obs_layout(md, zeros(ComplexF64, md.dm.n))
    n0 = size(H, 2) - length(ex.dofs)
    Hb = P.interpolate_tf(FB, H, sp)
    Y = P.synthesize(Hb[:, vcat(1:lay.p[end], n0+1:size(H, 2))], sp; input=:acceleration, taper=eq_taper)
    o = lay.p[end]
    res = Dict{String,Any}()
    for (q, rr, scale) in (("N", lay.N, 1.0), ("M", lay.M, 1.0), ("p_wall", lay.p, 1.0))
        A = Y[:, rr]; i = argmax(abs.(A)); it, jt = Tuple(CartesianIndices(A)[i])
        res[q] = Dict("peak" => abs(A[i]) * scale, "time" => (it - 1) * sp.dt)
    end
    ux = Y[:, o+1:o+ex.nli]; uy = Y[:, o+ex.nli+1:o+2ex.nli]
    dD = hcat([(ux[:, j] .- ux[:, j+ex.nh]) .* cos(ex.th[j]) .+ (uy[:, j] .- uy[:, j+ex.nh]) .* sin(ex.th[j]) for j in 1:ex.nh]...)
    i = argmax(abs.(dD)); it, jt = Tuple(CartesianIndices(dD)[i])
    res["dD"] = Dict("peak" => abs(dD[i]), "time" => (it - 1) * sp.dt, "theta_deg" => rad2deg(ex.th[jt]), "dD_over_D" => abs(dD[i]) / (2R0))
    if !isempty(ex.ring)
        pr = Y[:, o+2ex.nli+1:end] .* ps
        res["p_ring"] = Dict("peak" => maximum(abs, pr))
    else
        res["p_ring"] = Dict("peak" => 0.0)
    end
    res
end

function column_of(soil, yl, sp; GG=nothing, xi=nothing)
    nl = length(yl) - 1
    if GG === nothing
        r = P.column_eql(soil, yl, [curve_at(soil, -(yl[i] + yl[i+1]) / 2) for i in 1:nl], sp; input=:acceleration, control=:outcrop,
                         Rgamma=RG, tol=0.02, maxit=20, taper=eq_taper)
        # the free-field column must be strain-compatible: refuse a column that did not converge (EQL_ALLOW_COLUMN_CAP=1
        # accepts it with a warning, for diagnosis only)
        if !r.converged
            msg = "free-field column did not converge in $(r.iterations) iterations"
            get(ENV, "EQL_ALLOW_COLUMN_CAP", "0") == "1" ? @warn(msg) : error(msg)
        end
        return r
    end
    (; column=BiotColumn(yl, 1, Any[EQBiot(soil, GG[i] * soil.G, xi[i]) for i in 1:nl], soil), GG, xi)
end

out = Dict{String,Any}("case" => join(args, ":"), "level" => LEVEL, "workers" => NWORKERS, "zone" => ZONE, "surface_zone" => SURF, "radial_zone" => (r0=isfinite(RADZ.r0) ? RADZ.r0 : -1.0, rt=RADZ.rt), "Rgamma" => RG,
                       "liner" => LINER_KIND, "tl" => TL, "sigma_floor_Pa" => SIGMA_FLOOR, "eql_bulk" => get(ENV, "EQL_BULK", "nu"),
                       "box" => get(ENV, "CMP_BOX", ""), "pgas" => PGAS, "gamma" => string(GAMMA), "gmax_m" => GMAXM, "nolocal" => NOLOCAL,
                       "interface" => IFACE)
liner_of(s) = reference_liner(eql_sand(kD=1e-4))
t00 = time()
prev_state = nothing                     # converged (GG, xi) of the previous target (load continuation)
for target in PGAS
    global prev_state                    # script-level state carried across targets (soft scope)
    sp = scaled(target)
    d = Dict{String,Any}()
    if args[1] == "std"
        # total-stress EQL free field (undrained limit; equals the independent SHAKE-type code, B(b))
        ts = eql_sand(kD=1e-8)
        mdu0 = P.fd_model(; soil=eql_sand(kD=1e-7), liner=liner_of(ts), meshkw=level_kw(LEVEL; yrows=load_rows(LEVEL)), interface_stiffness=IFACE_K,
                          hydraulics=Dict(:wall => IMPERMEABLE, :surface => IMPERMEABLE))
        yl = P.mesh_ylines(mdu0)
        c = column_of(ts, yl, sp)
        d["free_field"] = Dict("iterations" => c.iterations, "GG" => c.GG, "xi" => c.xi, "peak_surface_acc_g" => maximum(abs, c.surface_acc) / 9.80665)
        for (lab, soil, hyd) in (("undrained", eql_sand(kD=1e-7), Dict(:wall => IMPERMEABLE, :surface => IMPERMEABLE)),
                                 ("drained", pressure_free_sand(1e-5), Dict(:wall => IMPERMEABLE, :surface => IMPERMEABLE)))
            t0 = time()
            md = lab == "undrained" ? mdu0 : P.fd_model(; soil, liner=liner_of(ts), meshkw=level_kw(LEVEL; yrows=load_rows(LEVEL)), hydraulics=hyd, interface_stiffness=IFACE_K)
            col = column_of(soil, yl, sp; GG=c.GG, xi=c.xi).column
            mdl = P.set_layered(md, col)          # all soil elements: fixed row properties (no 2-D iteration)
            ex = extra_dofs(md)
            H = sweep(mdl, FB, w -> P.ColumnField(P.column_solve(col, w; control=:outcrop)), ex.dofs; strains=false)
            d[lab] = peaks(md, H, ex, sp, md.ps)
            d[lab]["seconds"] = time() - t0; d[lab]["dofs"] = size(md.T, 2)
            @printf("STD %s %.1f g: N %.4g M %.4g p_wall %.4g dD %.4g mm p_ring %.4g (%.0f s)\n", lab, target, d[lab]["N"]["peak"], d[lab]["M"]["peak"],
                    d[lab]["p_wall"]["peak"], 1e3d[lab]["dD"]["peak"], d[lab]["p_ring"]["peak"], time() - t0); flush(stdout)
        end
    else
        kD = parse(Float64, args[2]); haskey(WALL, args[3]) || error("wall must be impermeable or free_draining"); wall = WALL[args[3]]
        soil = eql_sand(kD=kD)
        md = P.fd_model(; soil, liner=liner_of(soil), meshkw=level_kw(LEVEL; yrows=load_rows(LEVEL)), hydraulics=Dict(:wall => wall, :surface => IMPERMEABLE),
                       interface_stiffness=IFACE_K)
        yl = P.mesh_ylines(md); t0 = time()
        c = column_of(soil, yl, sp)
        ex = extra_dofs(md)
        w = P.eql_zone_weights(md; b0=ZONE.b0, bt=ZONE.bt, z0=SURF.z0, zt=SURF.zt, r0=RADZ.r0, rt=RADZ.rt)
        # EQL_TRACE=1 (revision R1): record the peak forces of every iteration of the 2-D update
        trace = Any[]
        trsp = Ref(sp)         # spectrum of the current stage (continuation stages trace with their own amplitude)
        tr(m, fc, incfun; strains, verbose) = begin
            Htr = sweep(m, fc, incfun, ex.dofs; strains)
            if get(ENV, "EQL_TRACE", "0") == "1"
                pk = peaks(md, Htr, ex, trsp[], md.ps)
                push!(trace, Dict("N" => pk["N"]["peak"], "M" => pk["M"]["peak"], "dD" => pk["dD"]["peak"], "p_wall" => pk["p_wall"]["peak"]))
                @printf("  TRACE iteration %d: N %.4g M %.4g dD %.4g mm p_wall %.4g\n", length(trace), pk["N"]["peak"], pk["M"]["peak"], 1e3pk["dD"]["peak"], pk["p_wall"]["peak"]); flush(stdout)
            end
            Htr
        end
        if NOLOCAL
            mdl = P.set_layered(md, c.column)
            H = sweep(mdl, FB, w -> P.ColumnField(P.column_solve(c.column, w; control=:outcrop)), ex.dofs; strains=false)
            d["full"] = peaks(md, H, ex, sp, md.ps)
            d["full"]["nolocal"] = true; d["full"]["seconds"] = time() - t0; d["full"]["dofs"] = size(md.T, 2)
            d["full"]["column_iterations"] = c.iterations; d["full"]["column_converged"] = c.converged
            d["full"]["wall_first_spacing"] = wall_first_spacing(md); d["full"]["wall_spacing_cap"] = Float64(md.mesh.info[:openings][1].dr)
            d["full"]["column_peak_surface_acc_g"] = maximum(abs, c.surface_acc) / 9.80665
            @printf("FULL-NOLOCAL kD %.0e %s %.1f g: N %.4g M %.4g p_wall %.4g dD %.4g mm (%.0f s)\n", kD, args[3], target,
                    d["full"]["N"]["peak"], d["full"]["M"]["peak"], d["full"]["p_wall"]["peak"], 1e3d["full"]["dD"]["peak"], time() - t0); flush(stdout)
            out["$(target)g"] = d
            continue
        end
        cfun = i -> curve_at(soil, -P.centroid(md.mesh, md.soil_int[i])[2])
        run2d(colm, spx, init0) = P.eql_tunnel(md, colm, cfun, spx, FB; input=:acceleration, control=:outcrop, Rgamma=RG, tol=EQLTOL,
                                              maxit=MAXIT, taper=eq_taper, verbose=true, init=init0, weight=w, transfer=tr,
                                              relax=RELAX, average=AVG, avg_length=AVGL, anderson=AND, measure=MEAS, variable=VAR, gamma=GAMMA)
        init0 = :row
        if !isempty(CONT) && prev_state !== nothing && target == 0.4
            steps = Any[]
            for pga in CONT
                global prev_state
                ts0 = time(); cs = column_of(soil, yl, scaled(pga))
                trsp[] = scaled(pga)
                rs = run2d(cs.column, scaled(pga), prev_state)
                trsp[] = sp
                rs.converged || @warn "continuation stage $(pga) g did not converge in $(rs.iterations) iterations"
                prev_state = (GG=rs.GG, xi=rs.xi)
                push!(steps, Dict("pga_g" => pga, "iterations" => rs.iterations, "converged" => rs.converged, "seconds" => time() - ts0,
                                  "history" => [Dict("it" => h.iteration, "max_dG" => h.max_dG, "max_dxi" => h.max_dxi, "wrms_dG" => h.wrms_dG,
                                                     "wrms_dxi" => h.wrms_dxi) for h in rs.history]))
                @printf("CONT step %.2f g: %d it, converged %s (%.0f s)\n", pga, rs.iterations, rs.converged, time() - ts0); flush(stdout)
            end
            d["continuation"] = steps
            d["continuation_all_converged"] = all(s -> s["converged"], steps)
            init0 = prev_state
        end
        r = run2d(c.column, sp, init0)
        prev_state = (GG=r.GG, xi=r.xi)
        d["full"] = peaks(md, r.H, ex, sp, md.ps)
        d["full"]["iterations"] = r.iterations; d["full"]["converged"] = r.converged; d["full"]["seconds"] = time() - t0
        d["full"]["relax"] = RELAX; d["full"]["maxit"] = MAXIT
        d["full"]["average"] = string(AVG); d["full"]["avg_length"] = AVGL; d["full"]["anderson"] = AND; d["full"]["measure"] = string(MEAS)
        d["full"]["variable"] = string(VAR); d["full"]["continuation_pga"] = CONT
        d["full"]["history"] = [Dict("it" => h.iteration, "max_dG" => h.max_dG, "max_dxi" => h.max_dxi, "wrms_dG" => h.wrms_dG,
                                     "wrms_dxi" => h.wrms_dxi, "n_sign_change" => h.n_sign_change) for h in r.history]
        if !isempty(DTAG)   # diagnosis of the 2-D iteration (addendum 10)
            d["full"]["diag_centroids"] = [collect(P.centroid(md.mesh, e)) for e in md.soil_int]
            d["full"]["diag_GG_final"] = r.GG
            d["full"]["diag_GG_hist"] = [h.GG for h in r.history[max(1, end - 2):end]]
            d["full"]["diag_dG_hist"] = [h.max_dG for h in r.history]
            if get(ENV, "EQL_DIAG_ALL", "0") == "1"    # revision R1: every iteration's G/G0 and peak strain per element
                d["full"]["diag_GG_all"] = [h.GG for h in r.history]
                d["full"]["diag_xi_all"] = [h.xi for h in r.history]          # damping used in each solve (frozen replays)
                d["full"]["diag_gamma_all"] = [h.gamma_max for h in r.history]
                d["full"]["diag_area"] = [P.corner_area(md.mesh, e) for e in md.soil_int]
                d["full"]["diag_weight"] = w
            end
        end
        # EQL_JACOBIAN = k (revision R1): Arnoldi estimate (k solves) of the dominant eigenvalues of the Jacobian of the
        # update in log effective strain at the last state; |lambda| > 1 means the plain iteration cannot converge there
        JACK = parse(Int, get(ENV, "EQL_JACOBIAN", "0"))
        if JACK > 0
            tj = time()
            trj(m, fc, incfun; strains, verbose) = sweep(m, fc, incfun, ex.dofs; strains)
            Sav = AVG === :element ? nothing : AVG === :length ? P.length_average_operator(md, AVGL)[1] : P.patch_average_operator(md)[1]
            Fmap(sv) = P.eql_strain_map(md, c.column, cfun, sp, FB, sv; Rgamma=RG, weight=w, input=:acceleration, control=:outcrop,
                                        taper=eq_taper, transfer=trj, gamma=GAMMA, average=AVG, S=Sav).s
            # base point: the strain state of the last solve (its properties are the curve values at the strain of the
            # solve before it, plain update); with one solve only, the state after the first update
            hs = r.history
            gav(h) = Sav === nothing ? h.gamma_max : Sav * h.gamma_max
            s0 = log.(clamp.(RG .* gav(hs[length(hs) >= 2 ? end - 1 : end]), P.GAMMA_FLOOR, 1.0))
            base_is_solved = length(hs) >= 2 && RELAX == 1 && AND == 0
            epss = parse.(Float64, split(get(ENV, "EQL_JAC_EPS", "0.02"), ","))
            jas = Any[]
            for (ie, ep) in enumerate(epss)
                push!(jas, P.eql_jacobian_arnoldi(Fmap, s0; k=JACK, eps=ep, mask=w .> 0, F0=ie == 1 ? nothing : jas[1].f0,
                                                  rng_seed=parse(Int, get(ENV, "EQL_JAC_SEED", "1"))))
            end
            ja = jas[1]
            d["full"]["jacobian_s0_sha256"] = bytes2hex(sha256(reinterpret(UInt8, s0)))
            d["full"]["jacobian_s0"] = s0
            if base_is_solved   # check: the properties at s0 are those of the last solve
                ge = exp.(s0); cv = [cfun(i) for i in eachindex(s0)]
                rowGG = [x for x in hs[1].GG]                      # first solve: row (column) properties
                GGs0 = [P.modulus_ratio(cv[i], ge[i]) for i in eachindex(s0)]; GGs0 = rowGG .+ w .* (GGs0 .- rowGG)
                d["full"]["jacobian_base_GG_mismatch"] = maximum(abs.(GGs0 .- hs[end].GG))
            end
            d["full"]["jacobian_eps_study"] = [Dict("eps" => j.eps, "values_re" => real.(j.values), "values_im" => imag.(j.values),
                                                    "ritz_residuals" => j.ritz_residuals) for j in jas]
            top = sortperm(abs.(ja.vector); rev=true)[1:min(30, length(ja.vector))]
            cen = [P.centroid(md.mesh, md.soil_int[i]) for i in top]
            d["full"]["jacobian"] = Dict("k" => ja.k, "eps" => ja.eps, "values_re" => real.(ja.values), "values_im" => imag.(ja.values),
                                         "ritz_residuals" => ja.ritz_residuals, "base_is_solved_state" => base_is_solved,
                                         "residual" => ja.residual, "H" => [ja.H[i, :] for i in 1:size(ja.H, 1)], "vector" => ja.vector,
                                         "vector_im" => ja.vector_im,
                                         "fixed_point_residual_max" => maximum(abs, (ja.f0 .- s0)[w .> 0]),
                                         "top_elements" => [Dict("i" => i, "x" => cen[j][1], "y" => cen[j][2], "v" => ja.vector[i], "w" => w[i])
                                                            for (j, i) in enumerate(top)], "seconds" => time() - tj)
            for j in jas
                @printf("JACOBIAN eps %.3g: lambda %s; Ritz residuals %s\n", j.eps, join([@sprintf("%.3f%+.3fi", real(z), imag(z)) for z in j.values[1:min(4, end)]], ", "),
                        join([@sprintf("%.2g", q) for q in j.ritz_residuals[1:min(4, end)]], ", "))
            end
            haskey(d["full"], "jacobian_base_GG_mismatch") && @printf("JACOBIAN base point = last solved state, G/G0 mismatch %.2e\n", d["full"]["jacobian_base_GG_mismatch"])
            @printf("JACOBIAN k %d: |lambda| %s; residual %.3g; |F(s0)-s0|max %.3g; largest components at %s (%.0f s)\n", ja.k,
                    join([@sprintf("%.3f%+.3fi", real(z), imag(z)) for z in ja.values[1:min(4, end)]], ", "), ja.residual,
                    d["full"]["jacobian"]["fixed_point_residual_max"],
                    join([@sprintf("(%.2f,%.2f)", cen[j][1], cen[j][2]) for j in 1:min(5, length(top))], " "), time() - tj); flush(stdout)
        end
        # revision R1: row (column), unweighted target (requested by the strain of the last solve) and assigned properties,
        # and their differences by weight class, area-weighted (acceptance of a restricted update zone)
        ar = [P.corner_area(md.mesh, e) for e in md.soil_int]
        if !isempty(DTAG)
            d["full"]["diag_row_GG"] = r.rowGG; d["full"]["diag_row_xi"] = r.rowxi
            d["full"]["diag_target_GG"] = r.GG_target; d["full"]["diag_target_xi"] = r.xi_target
            d["full"]["diag_assigned_GG"] = r.GG; d["full"]["diag_assigned_xi"] = r.xi
        end
        wcl = Dict("w0" => w .== 0, "taper" => 0 .< w .< 1, "w1" => w .== 1)
        d["full"]["target_vs_assigned"] = Dict(k => (any(m) ? Dict("area" => sum(ar[m]),
            "GG_mean" => sum(ar[m] .* abs.(r.GG_target[m] .- r.GG[m]) ./ r.GG[m]) / sum(ar[m]),
            "GG_max" => maximum(abs.(r.GG_target[m] .- r.GG[m]) ./ r.GG[m]),
            "xi_mean" => sum(ar[m] .* abs.(r.xi_target[m] .- r.xi[m]) ./ max.(r.xi[m], eps())) / sum(ar[m]),
            "xi_max" => maximum(abs.(r.xi_target[m] .- r.xi[m]) ./ max.(r.xi[m], eps()))) : nothing) for (k, m) in wcl)
        for k in ("w1", "taper", "w0")
            t = d["full"]["target_vs_assigned"][k]; t === nothing && continue
            @printf("  target vs assigned, %-5s area %7.2f m2: G/G0 mean %.3f max %.3f; xi mean %.3f max %.3f\n", k, t["area"],
                    t["GG_mean"], t["GG_max"], t["xi_mean"], t["xi_max"])
        end
        d["full"]["wall_first_spacing"] = wall_first_spacing(md); d["full"]["wall_spacing_cap"] = Float64(md.mesh.info[:openings][1].dr)
        d["full"]["column_converged"] = c.converged
        d["full"]["column_iterations"] = c.iterations; d["full"]["dofs"] = size(md.T, 2)
        isempty(trace) || (d["full"]["trace"] = trace)
        d["full"]["region_summary"] = P.eql_summary(md, r, sp, FB; input=:acceleration, taper=eq_taper, weight=w)
        rr = [i for i in eachindex(md.soil_int) if hypot(P.centroid(md.mesh, md.soil_int[i])[1], P.centroid(md.mesh, md.soil_int[i])[2] + H0) <= 2R0]
        d["full"]["GG_r_le_2R"] = [minimum(r.GG[rr]), maximum(r.GG[rr])]
        d["full"]["column_peak_surface_acc_g"] = maximum(abs, c.surface_acc) / 9.80665
        @printf("FULL kD %.0e %s zone %s %.1f g: N %.4g M %.4g p_wall %.4g dD %.4g mm p_ring %.4g, %d it, G/Gmax(r<=2R) %.3f-%.3f (%.0f s)\n", kD, args[3], ZONE_SPEC, target,
                d["full"]["N"]["peak"], d["full"]["M"]["peak"], d["full"]["p_wall"]["peak"], 1e3d["full"]["dD"]["peak"], d["full"]["p_ring"]["peak"],
                r.iterations, minimum(r.GG[rr]), maximum(r.GG[rr]), time() - t0); flush(stdout)
    end
    out["$(target)g"] = d
end
out["seconds"] = time() - t00; out["peak_rss_gib"] = peak_rss_gib(); out["worker_peak_rss_gib"] = worker_peaks()
PRTAG = haskey(ENV, "EQL_PML_RATIO") ? "_pr" * replace(ENV["EQL_PML_RATIO"], "." => "p") : ""
save("C_" * join(args, "_") * "_L$(LEVEL)" * ZTAG * STAG * (parse(Int, get(ENV, "EQL_JACOBIAN", "0")) > 0 ? "_jac" : "") * BTAG * RTAG * PTAG * DTAG * GTAG * PRTAG * review_tag(), out)
