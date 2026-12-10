# Earthquake problem file (schema "porowave-earthquake/1") and its analysis: a circular lined tunnel in uniform saturated
# ground under an earthquake record applied as a vertically incident SV wave; linear or equivalent-linear soil. The
# analysis is the one of the paper (Sections 4 and 6): free-field column (control motion at the surface, within the
# soil or as outcrop at its base), transfer functions of the two-dimensional model at a grid of frequencies, combination
# into time histories, and for equivalent-linear soil the update of the soil properties around the tunnel from the
# strains of the two-dimensional model. The mesh, the element rows, the absorbing layers and the frequencies follow the
# rules of the paper (Table 2) unless given explicitly.

const EQ_SCHEMA = "porowave-earthquake/1"
const EQ_MESH_LEVELS = Dict(0 => (Nth=64, Nl=4, hmax=1.0, dr_wall_R=1 / 50, Npml=16, nlambda=20),
                            1 => (Nth=96, Nl=6, hmax=0.67, dr_wall_R=1 / 100, Npml=24, nlambda=30),
                            2 => (Nth=144, Nl=9, hmax=0.45, dr_wall_R=1 / 200, Npml=36, nlambda=45))

struct EarthquakeProblem
    definition::Dict{String,Any}
    basedir::String
    R::Float64; H::Float64                        # radius and depth of the axis [m]
    soil::Biot
    curves::NamedTuple                           # Darendeli parameters (PI, OCR, K0, N, freq)
    liner::Elastic; tl::Float64; interface::Symbol
    wall::Symbol; surface::Symbol               # canonical hydraulic keys
    dt::Float64; acc::Vector{Float64}           # record [s], [m/s^2]
    pga::Union{Nothing,Float64}                 # target peak acceleration of the band-limited record [g]
    control::Symbol                             # :surface | :within | :outcrop
    analysis::Symbol                            # :linear | :equivalent_linear
    magnitude::Float64; tol::Float64; maxit::Int
    fmax::Float64; freqs::Vector{Float64}; nfft::Int
    level::Int; box::NamedTuple; rows::Any; zone::NamedTuple
end

eqhyd(s, where) = s == "impermeable" ? canonical_surface(:impermeable) : s == "free_draining" ? canonical_surface(:free_draining) :
                  perr(where, " must be \"impermeable\" or \"free_draining\", got \"", s, "\"")

"Read a record file: two columns (time [s], acceleration) or one column with `dt`; comment lines start with #."
function read_record(path::AbstractString; units::AbstractString="g", dt=nothing)
    isfile(path) || perr("record file not found: ", path)
    rows = Vector{Float64}[]
    for l in eachline(path)
        s = strip(l); (isempty(s) || startswith(s, "#")) && continue
        v = tryparse.(Float64, split(s, r"[\s,;]+"))
        any(isnothing, v) && perr("record ", path, ": cannot read the line \"", s, "\"")
        push!(rows, Float64.(v))
    end
    length(rows) >= 8 || perr("record ", path, ": fewer than 8 samples")
    nc = length(rows[1]); all(r -> length(r) == nc, rows) || perr("record ", path, ": rows of different length")
    if nc == 2
        t = first.(rows); a = last.(rows); h = t[2] - t[1]
        h > 0 && maximum(abs.(diff(t) .- h)) <= 1e-6 * h || perr("record ", path, ": the time column must be uniformly spaced")
        dt === nothing || abs(dt - h) <= 1e-9 * h || perr("record.dt (", dt, ") differs from the time step of the file (", h, ")")
        dt = h
    elseif nc == 1
        dt === nothing && perr("record ", path, ": a single-column record needs \"dt\"")
        a = first.(rows)
    else
        perr("record ", path, ": expected one or two columns, found ", nc)
    end
    scale = units == "g" ? 9.80665 : units == "m/s2" ? 1.0 : units == "cm/s2" ? 0.01 :
            perr("record.units must be \"g\", \"m/s2\" or \"cm/s2\"")
    (; dt=Float64(dt), acc=a .* scale)
end

"Parse and check an earthquake problem (Dict or JSON file)."
function EarthquakeProblem(d0::AbstractDict; basedir=pwd())
    d = plain(d0)
    check_keys(d, ("schema", "meta", "opening", "liner", "soil", "surface", "record", "analysis", "mesh"), "problem")
    get(d, "schema", "") == EQ_SCHEMA || perr("problem.schema must be \"", EQ_SCHEMA, "\"")
    op = getreq(d, "opening", "problem"); check_keys(op, ("shape", "radius", "depth", "wall"), "opening")
    str(op, "shape", "opening"; default="circle", options=("circle",))
    R = num(op, "radius", "opening"; positive=true); H = num(op, "depth", "opening"; positive=true)
    H > 1.5R || perr("opening.depth must exceed 1.5 radius (cover of at least half a radius above the crown)")
    wall = eqhyd(str(op, "wall", "opening"; default="impermeable"), "opening.wall")
    ln = getreq(d, "liner", "problem"); check_keys(ln, ("thickness", "E", "nu", "rho", "interface"), "liner")
    tl = num(ln, "thickness", "liner"; positive=true); tl < 0.5R || perr("liner.thickness must be smaller than half the radius")
    nul = num(ln, "nu", "liner"; default=0.2); -1 < nul < 0.5 || perr("liner.nu must lie in (-1, 0.5)")
    liner = Elastic(num(ln, "E", "liner"; positive=true) / (2(1 + nul)), nul, num(ln, "rho", "liner"; default=2500.0, positive=true))
    interface = Symbol(str(ln, "interface", "liner"; default="bonded", options=("bonded", "slip")))
    so = getreq(d, "soil", "problem")
    check_keys(so, ("preset", "G", "Vs", "nu", "porosity", "kD", "rho_s", "rho_f", "Ks", "Kf", "curves"), "soil")
    if haskey(so, "preset")
        str(so, "preset", "soil"; options=("reference",))
        for k in ("G", "Vs", "nu", "porosity", "rho_s", "rho_f")
            haskey(so, k) && perr("soil: the preset \"reference\" fixes ", k, "; only kD, Ks, Kf and curves may be given")
        end
        soil = production_material(; kD=num(so, "kD", "soil"; default=1e-5, positive=true),
                                   Ks=num(so, "Ks", "soil"; default=36e9, positive=true), Kf=num(so, "Kf", "soil"; default=2.2e9, positive=true))
    else
        nu = num(so, "nu", "soil"); -1 < nu < 0.5 || perr("soil.nu must lie in (-1, 0.5)")
        n = num(so, "porosity", "soil"); 0 < n < 1 || perr("soil.porosity must lie in (0, 1)")
        rho_s = num(so, "rho_s", "soil"; default=2650.0, positive=true); rho_f = num(so, "rho_f", "soil"; default=1000.0, positive=true)
        haskey(so, "G") == haskey(so, "Vs") && perr("soil: give either G (small-strain shear modulus) or Vs (shear wave velocity)")
        G = haskey(so, "G") ? num(so, "G", "soil"; positive=true) : num(so, "Vs", "soil"; positive=true)^2 * ((1 - n) * rho_s + n * rho_f)
        Ks = num(so, "Ks", "soil"; default=36e9, positive=true); Kf = num(so, "Kf", "soil"; default=2.2e9, positive=true)
        Kd = 2G * (1 + nu) / (3(1 - 2nu)); alpha = 1 - Kd / Ks
        alpha > n || perr("soil: the skeleton is too stiff for the grains (alpha = 1 - Kd/Ks = ", alpha, " <= porosity)")
        M = 1 / (n / Kf + (alpha - n) / Ks)
        soil = Biot(G=G, nu=nu, n=n, rho_s=rho_s, rho_f=rho_f, alpha=alpha, M=M, kD=num(so, "kD", "soil"; positive=true))
    end
    cv = get(so, "curves", Dict{String,Any}())
    cv isa AbstractDict || perr("soil.curves must be an object")
    check_keys(cv, ("type", "PI", "OCR", "K0", "cycles", "frequency"), "soil.curves")
    str(cv, "type", "soil.curves"; default="darendeli", options=("darendeli",))
    curves = (PI=num(cv, "PI", "soil.curves"; default=0.0, nonneg=true), OCR=num(cv, "OCR", "soil.curves"; default=1.0, positive=true),
              K0=num(cv, "K0", "soil.curves"; default=0.5, positive=true), N=num(cv, "cycles", "soil.curves"; default=10.0, positive=true),
              freq=num(cv, "frequency", "soil.curves"; default=1.0, positive=true))
    surface = eqhyd(str(d, "surface", "problem"; default="impermeable"), "surface")
    rc = getreq(d, "record", "problem"); check_keys(rc, ("file", "units", "dt", "pga", "motion"), "record")
    file = str(rc, "file", "record"); path = isabspath(file) ? file : joinpath(basedir, file)
    rec = read_record(path; units=str(rc, "units", "record"; default="g"), dt=haskey(rc, "dt") ? num(rc, "dt", "record"; positive=true) : nothing)
    pga = get(rc, "pga", nothing) === nothing ? nothing : num(rc, "pga", "record"; positive=true)
    control = Symbol(str(rc, "motion", "record"; default="outcrop", options=("outcrop", "within", "surface")))
    an = get(d, "analysis", Dict{String,Any}()); check_keys(an, ("type", "magnitude", "tolerance", "max_iterations", "fmax"), "analysis")
    analysis = Symbol(str(an, "type", "analysis"; default="equivalent_linear", options=("linear", "equivalent_linear")))
    fmax = num(an, "fmax", "analysis"; default=8.0, positive=true); fmax > 3.2 || perr("analysis.fmax must exceed 3.2 Hz")
    fmax < 0.5 / rec.dt || perr("analysis.fmax must be below the Nyquist frequency of the record (", 0.5 / rec.dt, " Hz)")
    freqs = vcat(collect(0.05:0.05:3.0), collect(3.1:0.1:fmax + 1e-9))
    # a cutoff off the 0.1 Hz grid is solved as the last frequency, so the taper band is covered by the grid
    fmax - freqs[end] > 1e-9 && push!(freqs, fmax)
    nfft = nextpow(2, ceil(Int, 1.5 * length(rec.acc)))
    me = get(d, "mesh", Dict{String,Any}()); check_keys(me, ("level", "box", "rows", "zone"), "mesh")
    level = int(me, "level", "mesh"; default=0); level in keys(EQ_MESH_LEVELS) || perr("mesh.level must be 0, 1 or 2")
    bx = get(me, "box", "auto")
    box = if bx == "auto"
        a = 16R; dd = H + 6R
        (a=a, d=dd, Lx=a + 4R, Ly=dd + 2R, Lpml=8R)
    else
        bx isa AbstractDict || perr("mesh.box must be \"auto\" or an object")
        check_keys(bx, ("a", "d", "Lx", "Ly", "Lpml"), "mesh.box")
        b = (a=num(bx, "a", "mesh.box"; positive=true), d=num(bx, "d", "mesh.box"; positive=true))
        b = (; b..., Lx=num(bx, "Lx", "mesh.box"; default=b.a + 4R, positive=true), Ly=num(bx, "Ly", "mesh.box"; default=b.d + 2R, positive=true),
             Lpml=num(bx, "Lpml", "mesh.box"; default=8R, positive=true))
        b.a > 1.3R && b.d > H + 1.3R && b.Lx > b.a && b.Ly > b.d || perr("mesh.box: need a > 1.3 R, d > depth + 1.3 R, Lx > a, Ly > d")
        b
    end
    rw = get(me, "rows", "auto")
    rows = rw == "auto" ? :auto : rw == "none" ? :none :
           (rw isa AbstractDict ? (check_keys(rw, ("design_pga",), "mesh.rows"); (design_pga=num(rw, "design_pga", "mesh.rows"; positive=true),)) :
            perr("mesh.rows must be \"auto\", \"none\" or {\"design_pga\": value}"))
    zn = get(me, "zone", [R, R])
    (zn isa AbstractVector && length(zn) == 2 && all(isnum, zn) && all(>=(0), zn)) || perr("mesh.zone must be [b0, bt] (two nonnegative lengths)")
    meta = get(d, "meta", Dict{String,Any}())
    EarthquakeProblem(d, basedir, R, H, soil, curves, liner, tl, interface, wall, surface, rec.dt, rec.acc, pga, control, analysis,
                      num(an, "magnitude", "analysis"; default=6.9, positive=true), num(an, "tolerance", "analysis"; default=0.02, positive=true),
                      int(an, "max_iterations", "analysis"; default=20, positive=true), fmax, freqs, nfft, level, box, rows,
                      (b0=Float64(zn[1]), bt=Float64(zn[2])))
end
EarthquakeProblem(path::AbstractString) = EarthquakeProblem(read_json(path); basedir=dirname(abspath(path)))

eq_taper(p::EarthquakeProblem) = f -> band_taper(f; hp=(0.05, 0.10), lp=(p.fmax - 1, p.fmax))
"Spectrum of the record, scaled so that the band-limited record has the target peak acceleration (if given)."
function eq_spectrum(p::EarthquakeProblem, pga=p.pga)
    sp = record_spectrum(p.acc, p.dt; N=p.nfft)
    pga === nothing && return sp
    tp = eq_taper(p)
    filt = inverse_real([sp.X[k] * tp(sp.f[k]) for k in eachindex(sp.f)], sp.N)[1:length(p.acc)]
    RecordSpectrum(sp.dt, sp.N, sp.nt, sp.f, sp.X .* (pga * 9.80665 / maximum(abs, filt)))
end
eq_curves(p::EarthquakeProblem, z) = DarendeliCurves(; PI=p.curves.PI, OCR=p.curves.OCR, N=p.curves.N, freq=p.curves.freq,
                                                     sigma_m=geostatic_mean_stress(p.soil, z; K0=p.curves.K0))
function eq_meshkw(p::EarthquakeProblem; level=p.level, yrows=Float64[])
    L = EQ_MESH_LEVELS[level]
    eq_mesh_kwargs(; R=p.R, H=p.H, tl=p.tl, Nth=L.Nth, Nl=L.Nl, hmax=L.hmax, dr_wall=p.R * L.dr_wall_R, Npml=L.Npml,
                   a=p.box.a, d=p.box.d, Lx=p.box.Lx, Ly=p.box.Ly, Lpml=p.box.Lpml, yrows, slip=p.interface === :slip)
end
eq_model(p::EarthquakeProblem; kw...) = fd_model(; soil=p.soil, liner=p.liner, meshkw=eq_meshkw(p; kw...),
                                                hydraulics=Dict(:wall => p.wall, :surface => p.surface), surface_x=[0.0])
function eq_column(p::EarthquakeProblem, yl, sp; linear=p.analysis === :linear)
    nl = length(yl) - 1
    column_eql(p.soil, yl, [eq_curves(p, -(yl[i] + yl[i+1]) / 2) for i in 1:nl], sp; input=:acceleration, control=p.control,
               Rgamma=strain_ratio(p.magnitude), tol=0.02, maxit=30, taper=eq_taper(p), linear)
end

"""
    eq_design(p; level=p.level, io=stdout)

Model of the problem with element rows from the wavelength rule of the paper: rows no thicker than the hmax of the level
and lambda_S / nlambda at fmax, with the strain-compatible modulus of the free-field column at the design PGA (the
target PGA, or `mesh.rows.design_pga`), repeated until the rule holds for the column of the designed rows. Returns
(model, rows, column, passes, rule_met).
"""
function eq_design(p::EarthquakeProblem; level=p.level, io=stdout)
    L = EQ_MESH_LEVELS[level]
    md = eq_model(p; level)
    p.rows === :none && return (; model=md, rows=mesh_ylines(md), passes=0, rule_met=nothing)
    dpga = p.rows isa NamedTuple ? p.rows.design_pga : p.pga
    sp = eq_spectrum(p, dpga); rho = density(p.soil)
    yl = mesh_ylines(md); ok = false; pass = 0
    pick(v) = yl[argmin(abs.(yl .- v))]
    for k in 1:6
        pass = k
        c = eq_column(p, yl, sp)
        top = pick(-p.H + 1.3p.R); bot = pick(-p.H - 1.3p.R)
        res = column_resolution(yl, c.GG .* p.soil.G, rho, p.fmax)
        free = [i for i in 1:length(yl)-1 if !(bot < (yl[i] + yl[i+1]) / 2 < top)]
        ok = k > 1 && all(res[i] >= L.nlambda * (1 - 1e-9) && yl[i] - yl[i+1] <= L.hmax * (1 + 1e-9) for i in free)
        @printf(io, "  rows pass %d: %d rows, fewest elements per shear wavelength at %.1f Hz outside the opening patch %.1f\n",
                k, length(yl) - 1, p.fmax, minimum(res[free]))
        ok && break
        fixed = sort(unique([0.0, top, bot, pick(-p.box.d), pick(-p.box.Ly)]); rev=true)
        yl = wavelength_rows(yl, c.GG .* p.soil.G, rho, p.fmax; nlambda=L.nlambda, hmax=L.hmax, fixed, keep=[(top, bot)])
        md = eq_model(p; level, yrows=yl); yl = mesh_ylines(md)
    end
    (; model=md, rows=yl, passes=pass, rule_met=ok)
end

"Peaks over the liner (or wall) and time of the histories Y (columns as in `layout`): magnitude, signed value, time, angle."
function eq_peaks(Y, lay, dt)
    out = Dict{String,Any}()
    for (q, cols, th) in (("N", lay.N, lay.theta), ("M", lay.M, lay.theta), ("p", lay.p, lay.theta_wall))
        A = Y[:, cols]; i = argmax(abs.(A)); it, jt = Tuple(CartesianIndices(A)[i])
        out[q] = Dict("peak" => abs(A[i]), "value" => A[i], "time" => (it - 1) * dt, "theta_deg" => mod(rad2deg(th[jt]), 360.0), "column" => jt)
    end
    out
end

"""
    run_earthquake(p::EarthquakeProblem, outdir; level=p.level, transfer=fd_transfer, io=stdout)

Earthquake analysis of the problem; writes summary.json, histories.csv, column.csv, soil_field.vtu (ParaView: G/Gmax,
damping and peak shear strain of every soil element) and (equivalent-linear) soil_field.csv into `outdir`; returns the
summary. `transfer` solves the model at a list of frequencies (default `fd_transfer`; the
command line passes a version distributed over worker processes).
"""
function run_earthquake(p::EarthquakeProblem, outdir::AbstractString; level=p.level, transfer=fd_transfer, io=stdout)
    mkpath(outdir); t0 = time()
    sp = eq_spectrum(p); tp = eq_taper(p)
    @printf(io, "record: %d samples, dt %.4g s, PGA %.3f g as given%s; %s motion; %s soil\n", length(p.acc), p.dt,
            maximum(abs, p.acc) / 9.80665, p.pga === nothing ? "" : @sprintf(", scaled to %.3f g (band-limited)", p.pga),
            p.control, p.analysis === :linear ? "linear" : "equivalent-linear")
    des = eq_design(p; level, io); md = des.model
    @printf(io, "model: level %d, %d elements, %d unknowns, %d element rows, box %.4g x %.4g m\n", level, size(md.mesh.E, 2),
            size(md.T, 2), length(des.rows) - 1, 2p.box.a, p.box.d)
    col = eq_column(p, des.rows, sp)
    linear = p.analysis === :linear
    w = linear ? nothing : eql_zone_weights(md; b0=p.zone.b0, bt=p.zone.bt)
    cfun = i -> eq_curves(p, -centroid(md.mesh, md.soil_int[i])[2])
    tr(m, fc, incfun; strains, verbose) = transfer(m, fc, incfun; strains, verbose)
    r = eql_tunnel(md, col.column, cfun, sp, p.freqs; input=:acceleration, control=p.control, Rgamma=strain_ratio(p.magnitude),
                   tol=p.tol, maxit=p.maxit, taper=tp, linear, verbose=!linear, init=:row, weight=w, transfer=tr)
    lay = r.layout
    Y = synthesize(interpolate_tf(p.freqs, r.H, sp)[:, 1:lay.p[end]], sp; input=:acceleration, taper=tp)
    pk = eq_peaks(Y, lay, sp.dt)
    near = [i for i in eachindex(md.soil_int) if hypot(centroid(md.mesh, md.soil_int[i])[1], centroid(md.mesh, md.soil_int[i])[2] + p.H) <= 2p.R]
    warn = String[]
    des.rule_met === false && push!(warn, "the element rows do not meet the wavelength rule after $(des.passes) passes")
    linear || col.converged || push!(warn, "the free-field column did not converge in $(col.iterations) iterations")
    if !linear
        r.converged || push!(warn, "the update of the soil around the tunnel did not converge in $(r.iterations) iterations (tolerance $(p.tol))")
        gmin = minimum(r.GG[near])
        gmin < 0.3 && push!(warn, @sprintf("G/Gmax falls to %.2f within two radii of the axis: large strains; the equivalent-linear method may not represent the response, and residual pore pressure needs a nonlinear effective-stress analysis", gmin))
        minimum(col.GG) < 0.3 && push!(warn, @sprintf("G/Gmax of the free-field column falls to %.2f: large strains (see above)", minimum(col.GG)))
    end
    summ = Dict{String,Any}("program" => "PoroWave " * string(pkgversion(PoroWave)), "schema" => EQ_SCHEMA,
        "analysis" => string(p.analysis), "motion" => string(p.control), "pga_target_g" => p.pga,
        "liner_peaks" => Dict(q => Dict(k => v for (k, v) in pk[q] if k != "column") for q in ("N", "M", "p")),
        "units" => Dict("N" => "N/m", "M" => "N m/m", "p" => "Pa (dynamic part)", "time" => "s", "theta_deg" => "degrees counterclockwise from the right springline"),
        "model" => Dict("level" => level, "elements" => size(md.mesh.E, 2), "unknowns" => size(md.T, 2), "rows" => length(des.rows) - 1,
                        "row_design_passes" => des.passes, "row_rule_met" => des.rule_met, "box" => Dict(pairs(p.box)), "frequencies" => length(p.freqs),
                        "fmax" => p.fmax, "nfft" => p.nfft),
        "free_field_column" => Dict("iterations" => col.iterations, "converged" => col.converged, "smallest_G_over_Gmax" => minimum(col.GG),
                                    "peak_surface_acceleration_g" => maximum(abs, col.surface_acc) / 9.80665) |>
                             d -> (linear ? delete!(d, "converged") : d),
        "warnings" => warn, "seconds" => time() - t0)
    if !linear
        summ["soil_update"] = Dict("iterations" => r.iterations, "converged" => r.converged, "tolerance" => p.tol,
                                   "smallest_G_over_Gmax_within_2R" => minimum(r.GG[near]), "zone" => Dict(pairs(p.zone)))
    end
    open(io2 -> JSON3.pretty(io2, summ), joinpath(outdir, "summary.json"), "w")
    open(joinpath(outdir, "histories.csv"), "w") do f
        println(f, "t_s,N_N_per_m,M_Nm_per_m,p_Pa  # at the angles of the peaks: N ", round(pk["N"]["theta_deg"]; digits=1),
                " deg, M ", round(pk["M"]["theta_deg"]; digits=1), " deg, p ", round(pk["p"]["theta_deg"]; digits=1), " deg")
        for i in axes(Y, 1)
            @printf(f, "%.4f,%.6g,%.6g,%.6g\n", (i - 1) * sp.dt, Y[i, lay.N[pk["N"]["column"]]], Y[i, lay.M[pk["M"]["column"]]], Y[i, lay.p[pk["p"]["column"]]])
        end
    end
    open(joinpath(outdir, "column.csv"), "w") do f
        println(f, "depth_top_m,depth_bottom_m,G_over_Gmax,damping_ratio,peak_strain")
        yl = col.column.y
        for i in 1:length(yl)-1
            @printf(f, "%.4f,%.4f,%.5f,%.5f,%.5g\n", -yl[i], -yl[i+1], col.GG[i], col.xi[i], col.gamma_max[i])
        end
    end
    # ParaView: the model with the soil properties and the peak shear strain of every updated soil element (other cells NaN)
    let ne = size(md.mesh.E, 2), pos = Dict(e => i for (i, e) in enumerate(md.soil_int))
        cellv(v) = [haskey(pos, e) ? Float64(v[pos[e]]) : NaN for e in 1:ne]
        write_vtu_file(joinpath(outdir, "soil_field.vtu"), md.mesh.X, md.mesh.E;
                       celldata=vcat(mesh_celldata(md.mesh), ["G_over_Gmax" => cellv(r.GG), "damping_ratio" => cellv(r.xi),
                                                              "peak_shear_strain" => cellv(r.history[end].gamma_max)]))
    end
    if !linear
        open(joinpath(outdir, "soil_field.csv"), "w") do f
            println(f, "x_m,y_m,G_over_Gmax,damping_ratio")
            for (i, e) in enumerate(md.soil_int)
                c = centroid(md.mesh, e); @printf(f, "%.4f,%.4f,%.5f,%.5f\n", c[1], c[2], r.GG[i], r.xi[i])
            end
        end
    end
    @printf(io, "liner peaks: N %.4g N/m (t %.2f s, %.0f deg), M %.4g N m/m (t %.2f s, %.0f deg), p %.4g Pa (t %.2f s, %.0f deg)\n",
            pk["N"]["peak"], pk["N"]["time"], pk["N"]["theta_deg"], pk["M"]["peak"], pk["M"]["time"], pk["M"]["theta_deg"],
            pk["p"]["peak"], pk["p"]["time"], pk["p"]["theta_deg"])
    linear || @printf(io, "soil update: %d iterations, converged %s, smallest G/Gmax within 2R %.3f\n", r.iterations, r.converged, minimum(r.GG[near]))
    for m in warn; println(io, "WARNING: ", m); end
    @printf(io, "wrote %s (%.0f s)\n", outdir, time() - t0)
    summ
end
