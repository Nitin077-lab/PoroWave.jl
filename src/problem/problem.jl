# Problem layer: a declarative description of a PoroWave run (schema "porowave-problem/1"),
# parsed from JSON or a Dict with strict validation, and serialised back with `to_json`.
#
# Schema "porowave-problem/1" uses the built-in circular tunnel mesh (`tunnel_mesh`), the Rayleigh incident wave
# through the DRM, PML truncation, harmonic analysis, impermeable or free-draining conditions on "surface" and "wall",
# and a bonded or full-slip liner. Imported Gmsh meshes, general openings and body-wave input use schema
# "porowave-problem/2" (geometry_problem.jl); `Problem` dispatches on the schema.
# SI units, time factor e^{-i omega t}; complex numbers are written as [re, im].
using JSON3

const PROBLEM_SCHEMA = "porowave-problem/1"

struct ProblemError <: Exception
    msg::String
end
Base.showerror(io::IO, e::ProblemError) = print(io, "ProblemError: ", e.msg)
perr(args...) = throw(ProblemError(string(args...)))

# ---------------------------------------------------------------------------------------------------------------------
# Specification types

"Mesh source. `kind` is :generator (`generator`, `params` = keyword arguments) or :gmsh (`file`; not accepted in schema porowave-problem/1, use schema porowave-problem/2)."
struct MeshSpec
    kind::Symbol
    generator::String
    params::Dict{Symbol,Any}
    file::String
end

"Incident wave: Rayleigh wave of the soil, hydraulic surface condition of the free field, and the amplitude ux0 =
U_x(0,0). `ux0_mode` records how ux0 was given: \"tust_drained\" / \"tust_undrained\" (TUST A = 1 normalisation,
`tust_ux0(mode, nu)`) or \"explicit\"."
struct IncidentSpec
    type::Symbol            # :rayleigh
    hydraulic::Symbol       # :sealed | :drained
    ux0::ComplexF64
    ux0_mode::String
    nu_ref::Union{Nothing,Float64}   # Poisson ratio used by tust_ux0 (default: the soil's)
end

struct LoadingSpec
    type::Symbol            # :drm
    incident::IncidentSpec
end

"PML box: `x0`, `y0`, `L` (nothing = taken from the generator: Lx, -Ly, Lpml); design by `design_pml` with
`attenuation`, `reach`, `m`, `xref` (nothing = x0), or an explicit `beta` = beta_r + i beta_i overriding the design."
struct PMLSpec
    x0::Union{Nothing,Float64}
    y0::Union{Nothing,Float64}
    L::Union{Nothing,Float64}
    attenuation::Float64
    reach::Float64
    m::Int
    xref::Union{Nothing,Float64}
    beta::Union{Nothing,ComplexF64}
end

"Harmonic analysis; the frequency is given by exactly one of omega [rad/s], f [Hz], k [1/m] (real part of the
Rayleigh wavenumber, via `omega_for_k`), lambda [m] or lambda_over_R [-]."
struct AnalysisSpec
    type::Symbol            # :harmonic
    key::Symbol             # :omega | :f | :k | :lambda | :lambda_over_R
    value::Float64
end

struct SolverOptions
    backend::Symbol                   # :umfpack or optional :mumps
    refine::Int                       # 1 (fixed in solve_constrained)
    pressure_scale::Union{String,Float64}   # "G" or a positive number
    nq::Int
    wall_constraint::Symbol           # :nodal | :weak
    q8::Bool                          # equal-order UWQ8 / ElasticQ8R mode
    inertia::Symbol                   # full (default) or up
end

"Boundary condition on a node set: dirichlet (outer, zero on existing scattered U/W DOFs), sealed / drained (surface, wall), bonded / slip
(liner_outer: soil-liner interface)."
struct BC
    type::Symbol
    set::String
    data::Dict{String,Any}
end

"Requested output: :wall (wall.json), :liner (liner.json), :vtu (field.vtu), :points (points.json), :summary."
struct OutputSpec
    type::Symbol
    file::String
    options::Dict{String,Any}
end

struct Problem
    schema::String
    mesh::MeshSpec
    materials::Dict{String,Any}            # name => Biot | Elastic
    assign::Dict{String,String}            # element group => material name
    regions::Dict{String,Vector{String}}   # region => element groups
    bcs::Vector{BC}
    loading::LoadingSpec
    pml::PMLSpec
    analysis::AnalysisSpec
    solver::SolverOptions
    outputs::Vector{OutputSpec}
    meta::Dict{String,Any}
end

# ---------------------------------------------------------------------------------------------------------------------
# Tables of what the tunnel generator provides

const TUNNEL_MESH_KEYS = (:R, :h, :tl, :Nl, :Nth, :Ls, :dr_wall, :gr, :gout, :hmax, :a, :d, :Lx, :Ly, :Lpml, :Npml, :hsq,
                          :htop, :dy_surf, :gsurf)
const TUNNEL_MESH_REQUIRED = (:R, :h, :hmax, :a, :d, :Lx, :Ly, :Lpml)
const TUNNEL_MESH_INTS = (:Nl, :Nth, :Npml)
const TUNNEL_GROUPS = ("soil", "liner")                       # element groups (mesh.mat 1, 2)
const TUNNEL_SETS = ("outer", "surface", "wall", "liner_outer", "liner_inner")
const TUNNEL_REGIONS = Dict("interior" => ["soil", "liner"], "layer" => ["soil"], "exterior" => ["soil"], "pml" => ["soil"])
const BIOT_KEYS = ("type", "preset", "G", "nu", "n", "rho_s", "rho_f", "alpha", "M", "invM", "kD", "g", "tau", "Ks", "Kf", "Sr", "pg", "z_ref", "drag_model", "MJ")
const ELASTIC_KEYS = ("type", "E", "G", "nu", "rho")
const OUTPUT_TYPES = (:wall, :liner, :vtu, :points, :summary)
const VTU_FIELDS = (:U, :W, :p, :Wrec, :stress)

# ---------------------------------------------------------------------------------------------------------------------
# Parsing helpers

"Recursive conversion of JSON3 objects / arrays to Dict{String,Any} / Vector{Any}."
plain(x::JSON3.Object) = Dict{String,Any}(string(k) => plain(v) for (k, v) in x)
plain(x::JSON3.Array) = Any[plain(v) for v in x]
plain(x::AbstractDict) = Dict{String,Any}(string(k) => plain(v) for (k, v) in x)
plain(x::AbstractVector) = Any[plain(v) for v in x]
plain(x) = x

"Read a JSON file into nested Dict{String,Any}."
read_json(path::AbstractString) = (isfile(path) || perr("problem file not found: ", path); plain(JSON3.read(read(path, String))))

ctx(path...) = join(string.(path), ".")

function getreq(d::AbstractDict, key, where)
    haskey(d, key) || perr("missing required key \"", key, "\" in ", where)
    d[key]
end
function check_keys(d::AbstractDict, allowed, where)
    for k in keys(d)
        k in allowed || perr("unknown key \"", k, "\" in ", where, " (allowed: ", join(allowed, ", "), ")")
    end
end
isnum(x) = x isa Real && !(x isa Bool)
function num(d::AbstractDict, key, where; default=nothing, positive=false, nonneg=false, finite=true)
    haskey(d, key) || (default === nothing ? perr("missing required key \"", key, "\" in ", where) : return default)
    v = d[key]
    isnum(v) || perr(where, ".", key, " must be a number, got ", repr(v))
    v = Float64(v)
    finite && !isfinite(v) && perr(where, ".", key, " must be finite")
    positive && v <= 0 && perr(where, ".", key, " must be > 0, got ", v)
    nonneg && v < 0 && perr(where, ".", key, " must be >= 0, got ", v)
    v
end
function int(d::AbstractDict, key, where; default=nothing, positive=false)
    haskey(d, key) || (default === nothing ? perr("missing required key \"", key, "\" in ", where) : return default)
    v = d[key]
    (isnum(v) && isfinite(v) && isinteger(v) && typemin(Int) <= v < typemax(Int)) || perr(where, ".", key, " must be a finite representable integer, got ", repr(v))
    v = Int(v)
    positive && v <= 0 && perr(where, ".", key, " must be > 0, got ", v)
    v
end
function str(d::AbstractDict, key, where; default=nothing, options=nothing)
    haskey(d, key) || (default === nothing ? perr("missing required key \"", key, "\" in ", where) : return default)
    v = d[key]
    v isa AbstractString || perr(where, ".", key, " must be a string, got ", repr(v))
    options === nothing || v in options || perr(where, ".", key, " must be one of ", join(options, ", "), "; got \"", v, "\"")
    String(v)
end
function bool(d::AbstractDict, key, where; default=false)
    haskey(d, key) || return default
    v = d[key]
    v isa Bool || perr(where, ".", key, " must be true or false, got ", repr(v))
    v
end
"Complex number from JSON: a real number or [re, im]."
function cplx_in(v, where)
    isnum(v) && isfinite(v) && return ComplexF64(v)
    (v isa AbstractVector && length(v) == 2 && all(x -> isnum(x) && isfinite(x), v)) || perr(where, " must be a number or [re, im], got ", repr(v))
    ComplexF64(v[1], v[2])
end
cplx_out(z::Complex) = [real(z), imag(z)]

# ---------------------------------------------------------------------------------------------------------------------
# Section parsers

function parse_mesh(d, where)
    d isa AbstractDict || perr(where, " must be an object")
    if haskey(d, "gmsh")
        perr("mesh form {\"gmsh\": ...} is not part of schema porowave-problem/1; use schema porowave-problem/2 for Gmsh meshes, or ",
             "use {\"generator\": \"tunnel_mesh\", \"params\": {...}}")
    end
    check_keys(d, ("generator", "params"), where)
    gen = str(d, "generator", where; options=("tunnel_mesh",))
    p = getreq(d, "params", where)
    p isa AbstractDict || perr(where, ".params must be an object")
    pw = where * ".params"
    params = Dict{Symbol,Any}()
    for (k, v) in p
        ks = Symbol(k)
        ks in TUNNEL_MESH_KEYS || perr("unknown tunnel_mesh parameter \"", k, "\" in ", pw, " (allowed: ",
                                       join(string.(TUNNEL_MESH_KEYS), ", "), ")")
        if ks in TUNNEL_MESH_INTS
            params[ks] = int(p, k, pw; positive=true)
        elseif v === nothing
            continue                                  # null = generator default
        else
            params[ks] = num(p, k, pw)
        end
    end
    for k in TUNNEL_MESH_REQUIRED
        haskey(params, k) || perr("missing tunnel_mesh parameter \"", k, "\" in ", pw, " (required: ",
                                  join(string.(TUNNEL_MESH_REQUIRED), ", "), ")")
    end
    for k in (:dr_wall, :hmax, :hsq, :htop, :dy_surf, :Ls)
        haskey(params,k) && params[k] <= 0 && perr(pw, ".", k, " must be positive")
    end
    for k in (:gr, :gout, :gsurf)
        haskey(params,k) && params[k] <= 1 && perr(pw, ".", k, " must exceed one")
    end
    R, h = params[:R], params[:h]
    R >= 0 || perr(pw, ".R must be >= 0 (0 = free field)")
    h > 0 || perr(pw, ".h must be > 0")
    R > 0 && h <= R && perr(pw, ": the tunnel must be below the surface (h > R)")
    Nth = get(params, :Nth, 64)
    Nth >= 4 && Nth % 4 == 0 || perr(pw, ".Nth must be a multiple of 4, got ", Nth)
    tl = get(params, :tl, 0.0)
    tl >= 0 || perr(pw, ".tl must be >= 0")
    tl > 0 && tl >= R && perr(pw, ".tl (liner thickness) must be smaller than R")
    Ls = get(params, :Ls, R > 0 ? min(h, 2.5R) : 2.0)
    a, dd, Lx, Ly = params[:a], params[:d], params[:Lx], params[:Ly]
    a > Ls || perr(pw, ": need a > Ls (DRM interior half-width a = ", a, ", O-grid square Ls = ", Ls, ")")
    dd > h + Ls || perr(pw, ": need d > h + Ls (DRM interior depth d = ", dd, ", h + Ls = ", h + Ls, ")")
    Lx > a || perr(pw, ": need Lx > a")
    Ly > dd || perr(pw, ": need Ly > d")
    params[:Lpml] > 0 || perr(pw, ".Lpml must be > 0")
    get(params, :hmax, 1.0) > 0 || perr(pw, ".hmax must be > 0")
    MeshSpec(:generator, gen, params, "")
end

function parse_material(name, d)
    try
        return parse_material_values(name, d)
    catch e
        e isa ArgumentError || rethrow()
        perr("materials.", name, ": ", sprint(showerror,e))
    end
end

function parse_material_values(name, d)
    where = ctx("materials", name)
    d isa AbstractDict || perr(where, " must be an object")
    t = str(d, "type", where; options=("Biot", "Elastic"))
    if t == "Biot"
        check_keys(d, BIOT_KEYS, where)
        if haskey(d, "preset")
            preset = str(d, "preset", where; options=("production_material",))
            for k in ("G", "nu", "n", "rho_s", "rho_f", "alpha", "M", "invM", "g")
                haskey(d, k) && perr(where, ": preset \"", preset, "\" fixes ", k, "; only kD, Ks, Kf, tau may be overridden")
            end
            # Opt-in partial saturation: Sr (default 1) with gas pressure pg [Pa] or depth z_ref [m] (pg = p_atm + rho_w g z_ref).
            Sr = num(d, "Sr", where; default=1.0, positive=true)
            haskey(d, "pg") && haskey(d, "z_ref") && perr(where, ": give either pg or z_ref, not both")
            pg = haskey(d, "pg") ? num(d, "pg", where; positive=true) : haskey(d, "z_ref") ? gas_pressure(num(d, "z_ref", where; nonneg=true)) : nothing
            Sr == 1 && pg !== nothing && perr(where, ": pg / z_ref apply only to partial saturation (Sr < 1)")
            Sr < 1 && pg === nothing && perr(where, ": partial saturation (Sr < 1) needs pg or z_ref")
            kw = Sr == 1 ? (;) : (; Sr=Sr, pg=pg)
            haskey(d, "drag_model") && (kw = (; kw..., drag_model=Symbol(str(d, "drag_model", where; options=("constant", "jkd"))),
                                              MJ=num(d, "MJ", where; default=1.0, positive=true)))
            haskey(d, "MJ") && !haskey(d, "drag_model") && perr(where, ".MJ applies only with \"drag_model\": \"jkd\"")
            return production_material(; kD=num(d, "kD", where; default=1e-5, positive=true), Ks=num(d, "Ks", where; default=36e9, positive=true),
                                       Kf=num(d, "Kf", where; default=2.2e9, positive=true), tau=num(d, "tau", where; default=1.0), kw...)
        end
        for k in ("Ks", "Kf", "Sr", "pg", "z_ref")
            haskey(d, k) && perr(where, ".", k, " is only used with \"preset\": \"production_material\"")
        end
        G = num(d, "G", where; positive=true); nu = num(d, "nu", where)
        -1 < nu < 0.5 || perr(where, ".nu must lie in (-1, 0.5), got ", nu)
        n = num(d, "n", where); 0 < n < 1 || perr(where, ".n (porosity) must lie in (0, 1), got ", n)
        rho_s = num(d, "rho_s", where; positive=true); rho_f = num(d, "rho_f", where; positive=true)
        alpha = num(d, "alpha", where); n <= alpha <= 1 || perr(where, ".alpha must lie in [n, 1], got ", alpha)
        haskey(d, "M") && haskey(d, "invM") && perr(where, ": give either M or invM, not both")
        haskey(d, "M") || haskey(d, "invM") || perr(where, ": a Biot material needs M (0 = pressure-free) or invM (0 = incompressible constituents)")
        iM = haskey(d, "M") ? (M = num(d, "M", where; nonneg=true); M == 0 ? Inf : 1 / M) : num(d, "invM", where; nonneg=true, finite=false)
        kD = num(d, "kD", where; positive=true); g = num(d, "g", where; default=9.8, positive=true)
        tau = num(d, "tau", where; default=1.0); tau >= 1 || perr(where, ".tau (tortuosity) must be >= 1, got ", tau)
        haskey(d, "MJ") && !haskey(d, "drag_model") && perr(where, ".MJ applies only with \"drag_model\": \"jkd\"")
        haskey(d, "drag_model") || return Biot(G, nu, n, rho_s, rho_f, alpha, iM, kD, g, tau)
        return Biot(G, nu, n, rho_s, rho_f, alpha, iM, kD, g, tau, :full, Symbol(str(d, "drag_model", where; options=("constant", "jkd"))),
                    num(d, "MJ", where; default=1.0, positive=true))
    else
        check_keys(d, ELASTIC_KEYS, where)
        haskey(d, "E") && haskey(d, "G") && perr(where, ": give either E or G, not both")
        haskey(d, "E") || haskey(d, "G") || perr(where, ": an Elastic material needs E or G")
        nu = num(d, "nu", where); -1 < nu < 0.5 || perr(where, ".nu must lie in (-1, 0.5), got ", nu)
        rho = num(d, "rho", where; positive=true)
        G = haskey(d, "G") ? num(d, "G", where; positive=true) : num(d, "E", where; positive=true) / (2(1 + nu))
        return Elastic(G, nu, rho)
    end
end

function parse_incident(d, where)
    d isa AbstractDict || perr(where, " must be an object")
    check_keys(d, ("type", "hydraulic", "ux0", "nu_ref"), where)
    t = str(d, "type", where; options=("rayleigh",))
    hyd = Symbol(str(d, "hydraulic", where; options=("sealed", "drained")))
    nu_ref = haskey(d, "nu_ref") ? num(d, "nu_ref", where) : nothing
    nu_ref === nothing || -1 < nu_ref < 0.5 || perr(where, ".nu_ref must lie in (-1,0.5)")
    u = get(d, "ux0", 1.0)
    if u isa AbstractString
        u in ("tust_drained", "tust_undrained") || perr(where, ".ux0 must be \"tust_drained\", \"tust_undrained\", a number or [re, im]; got \"", u, "\"")
        return IncidentSpec(Symbol(t), hyd, NaN + 0im, String(u), nu_ref)      # resolved against the soil's nu in solve
    end
    nu_ref === nothing || perr(where, ".nu_ref is only used with ux0 = \"tust_drained\" / \"tust_undrained\"")
    IncidentSpec(Symbol(t), hyd, cplx_in(u, where * ".ux0"), "explicit", nothing)
end

function parse_loading(d, where)
    d isa AbstractDict || perr(where, " must be an object")
    check_keys(d, ("type", "incident"), where)
    t = str(d, "type", where; options=("drm",))
    LoadingSpec(Symbol(t), parse_incident(getreq(d, "incident", where), where * ".incident"))
end

function parse_pml(d, where)
    d isa AbstractDict || perr(where, " must be an object (the tunnel mesh always carries PML strips)")
    check_keys(d, ("x0", "y0", "L", "attenuation", "reach", "m", "xref", "beta"), where)
    opt(k; kw...) = haskey(d, k) ? num(d, k, where; kw...) : nothing
    x0 = opt("x0"; positive=true); y0 = opt("y0"); L = opt("L"; positive=true); xref = opt("xref"; positive=true)
    y0 === nothing || y0 < 0 || perr(where, ".y0 must be negative (stretching below y0)")
    beta = haskey(d, "beta") ? cplx_in(d["beta"], where * ".beta") : nothing
    beta === nothing || imag(beta) > 0 || perr(where, ".beta needs Im(beta) > 0 (attenuation)")
    PMLSpec(x0, y0, L, num(d, "attenuation", where; default=10.0, positive=true), num(d, "reach", where; default=30.0, nonneg=true),
            int(d, "m", where; default=2, positive=true), xref, beta)
end

function parse_analysis(d, where)
    d isa AbstractDict || perr(where, " must be an object")
    check_keys(d, ("type", "omega", "f", "k", "lambda", "lambda_over_R"), where)
    t = str(d, "type", where; options=("harmonic",))
    keys_ = [k for k in ("omega", "f", "k", "lambda", "lambda_over_R") if haskey(d, k)]
    length(keys_) == 1 || perr(where, ": give exactly one of omega, f, k, lambda, lambda_over_R (got ",
                               isempty(keys_) ? "none" : join(keys_, ", "), ")")
    AnalysisSpec(Symbol(t), Symbol(keys_[1]), num(d, keys_[1], where; positive=true))
end

function parse_solver(d, where)
    d === nothing && (d = Dict{String,Any}())
    d isa AbstractDict || perr(where, " must be an object")
    check_keys(d, ("backend", "refine", "pressure_scale", "nq", "wall_constraint", "q8", "inertia"), where)
    backend = Symbol(str(d, "backend", where; default="umfpack", options=("umfpack","mumps")))
    refine = int(d, "refine", where; default=1)
    refine == 1 || perr(where, ".refine: only 1 is available (fixed in solve_constrained)")
    psc = get(d, "pressure_scale", "G")
    if psc isa AbstractString
        psc == "G" || perr(where, ".pressure_scale must be \"G\" or a positive number")
        psc = "G"
    else
        psc = num(d, "pressure_scale", where; positive=true)
    end
    nq = int(d, "nq", where; default=3); nq >= 3 || perr(where, ".nq must be >= 3 for the supported quadratic elements")
    wc = Symbol(str(d, "wall_constraint", where; default="nodal", options=("nodal", "weak")))
    q8 = bool(d, "q8", where)
    q8 && perr(where, ".q8: the problem-file release supports the production Q9/Q1 path only; the UWQ8 comparison remains a separate qualified-scope driver")
    SolverOptions(backend, refine, psc, nq, wc, q8, Symbol(str(d,"inertia",where;default="full",options=("full","up"))))
end

"Leaky-lining parameters of a boundary object: leakance = k_l/t_l [1/s], or k_l [m/s] and t_l [m]."
function parse_leakance(d, where)
    check_keys(d, ("type", "set", "leakance", "k_l", "t_l"), where)
    if haskey(d, "leakance")
        (haskey(d, "k_l") || haskey(d, "t_l")) && perr(where, ": give either leakance or k_l and t_l, not both")
        return num(d, "leakance", where; positive=true)
    end
    haskey(d, "k_l") && haskey(d, "t_l") || perr(where, ": a leaky wall needs leakance (k_l/t_l, 1/s) or both k_l and t_l")
    num(d, "k_l", where; positive=true) / num(d, "t_l", where; positive=true)
end

function parse_bc(d, i)
    where = "bcs[$i]"
    d isa AbstractDict || perr(where, " must be an object")
    t = str(d, "type", where; options=("dirichlet", "sealed", "drained", "leaky", "bonded", "slip"))
    s = str(d, "set", where; options=TUNNEL_SETS)
    data = Dict{String,Any}()
    if t == "dirichlet"
        check_keys(d, ("type", "set", "U", "W", "p"), where)
        s == "outer" || perr(where, ": dirichlet conditions are only available on the \"outer\" boundary (zero U, W) in this version")
        for k in ("U", "W")
            haskey(d, k) || continue
            v = d[k]
            ((v isa AbstractVector && length(v) == 2 && all(x -> isnum(x) && x == 0, v)) || (isnum(v) && v == 0)) ||
                perr(where, ".", k, " must be [0, 0] (only homogeneous outer conditions are available)")
            data[k] = [0.0, 0.0]
        end
        haskey(d, "p") && perr(where, ": an independently prescribed pressure at the outer PML boundary is unsupported; the driver fixes U/W only")
    elseif t in ("sealed", "drained")
        check_keys(d, ("type", "set"), where)
        s in ("surface", "wall") || perr(where, ": ", t, " conditions are available on \"surface\" and \"wall\" only (got \"", s, "\")")
    elseif t == "leaky"
        data["leakance"] = parse_leakance(d, where)
        s == "wall" || perr(where, ": the leaky condition is available on \"wall\" only (got \"", s, "\")")
    else
        check_keys(d, ("type", "set", "master"), where)
        s == "liner_outer" || perr(where, ": the ", t, " interface condition applies to the set \"liner_outer\" (got \"", s, "\")")
        m = str(d, "master", where; default="wall", options=("wall",)); data["master"] = m
    end
    BC(Symbol(t), s, data)
end

function parse_output(d, i, lined)
    where = "outputs[$i]"
    d isa AbstractDict || perr(where, " must be an object")
    t = str(d, "type", where; options=string.(OUTPUT_TYPES))
    opts = Dict{String,Any}()
    if t == "vtu"
        check_keys(d, ("type", "file", "fields", "phases", "total"), where)
        fl = get(d, "fields", Any[string(f) for f in VTU_FIELDS])
        fl isa AbstractVector || perr(where, ".fields must be a list")
        for f in fl
            f isa AbstractString && Symbol(f) in VTU_FIELDS || perr(where, ".fields: unknown field ", repr(f), " (allowed: ", join(string.(VTU_FIELDS), ", "), ")")
        end
        opts["fields"] = String[String(f) for f in fl]
        opts["phases"] = int(d, "phases", where; default=0); opts["phases"] >= 0 || perr(where, ".phases must be >= 0")
        opts["total"] = bool(d, "total", where; default=true)
        file = str(d, "file", where; default="field.vtu")
    elseif t == "points"
        check_keys(d, ("type", "file", "points", "total"), where)
        pts = getreq(d, "points", where)
        (pts isa AbstractVector && !isempty(pts) && all(p -> p isa AbstractVector && length(p) == 2 && all(x -> isnum(x) && isfinite(x), p), pts)) ||
            perr(where, ".points must be a non-empty list of [x, y]")
        opts["points"] = [(Float64(p[1]), Float64(p[2])) for p in pts]
        opts["total"] = bool(d, "total", where; default=true)
        file = str(d, "file", where; default="points.json")
    else
        check_keys(d, ("type", "file", "recovered"), where)
        t == "liner" && !lined && perr(where, ": liner output requested but the mesh has no liner (params.tl = 0)")
        t == "wall" && (opts["recovered"] = bool(d, "recovered", where; default=true))
        file = str(d, "file", where; default=t * ".json")
    end
    occursin(r"^[A-Za-z0-9][A-Za-z0-9_.-]*$", file) || perr(where, ".file must be a simple filename within the output directory")
    file == "problem.json" && perr(where, ".file is reserved")
    file == "summary.json" && t != "summary" && perr(where, ".file is reserved for summary output")
    OutputSpec(Symbol(t), file, opts)
end

default_outputs(lined) = (o = OutputSpec[OutputSpec(:wall, "wall.json", Dict{String,Any}("recovered" => true))];
                          lined && push!(o, OutputSpec(:liner, "liner.json", Dict{String,Any}()));
                          o)

# ---------------------------------------------------------------------------------------------------------------------
# Problem constructors

"""
    Problem(path::AbstractString)
    Problem(d::AbstractDict)

Parse and validate a problem definition (schema "porowave-problem/1"). Throws `ProblemError` with the
offending key on any inconsistency. Sections: mesh, materials, assign, regions (optional), bcs, loading, pml, analysis,
solver (optional), outputs (optional), meta (optional, free).
"""
function Problem(path::AbstractString)
    d=read_json(path)
    get(d,"schema",nothing)=="porowave-static-verification/1" && return StaticVerificationProblem(d;basedir=dirname(abspath(path)))
    get(d,"schema",nothing)=="porowave-problem/2" && return GeometryProblem(d;basedir=dirname(abspath(path)))
    Problem(d)
end
function Problem(d0::AbstractDict)
    d = plain(d0)
    get(d,"schema",nothing)=="porowave-static-verification/1" && return StaticVerificationProblem(d)
    get(d,"schema",nothing)=="porowave-problem/2" && return GeometryProblem(d)
    check_keys(d, ("schema", "mesh", "materials", "assign", "regions", "bcs", "loading", "pml", "analysis", "solver", "outputs", "meta"), "problem")
    schema = str(d, "schema", "problem"; default="<missing>")
    schema == PROBLEM_SCHEMA || perr("problem.schema must be \"", PROBLEM_SCHEMA, "\" (got \"", schema, "\")")
    mesh = parse_mesh(getreq(d, "mesh", "problem"), "mesh")
    lined = get(mesh.params, :tl, 0.0) > 0
    # materials
    md = getreq(d, "materials", "problem")
    md isa AbstractDict && !isempty(md) || perr("problem.materials must be a non-empty object {name: material}")
    materials = Dict{String,Any}(string(k) => parse_material(string(k), v) for (k, v) in md)
    # assignment
    ad = getreq(d, "assign", "problem")
    ad isa AbstractDict || perr("problem.assign must be an object {element group: material name}")
    assign = Dict{String,String}()
    for (g, mname) in ad
        g in TUNNEL_GROUPS || perr("assign: unknown element group \"", g, "\" (tunnel_mesh provides: ", join(TUNNEL_GROUPS, ", "), ")")
        mname isa AbstractString && haskey(materials, mname) || perr("assign.", g, ": \"", mname, "\" is not a defined material (", join(sort(collect(keys(materials))), ", "), ")")
        assign[String(g)] = String(mname)
    end
    haskey(assign, "soil") || perr("assign: the group \"soil\" must be assigned a material")
    lined && !haskey(assign, "liner") && perr("assign: the mesh has a liner (params.tl > 0) but the group \"liner\" has no material")
    !lined && haskey(assign, "liner") && perr("assign: a liner material is assigned but the mesh has no liner (set params.tl > 0)")
    soil = materials[assign["soil"]]
    if lined
        materials[assign["liner"]] isa Elastic || perr("assign.liner: the liner must be an Elastic material")
    end
    # regions
    regions = Dict{String,Vector{String}}(k => filter(g -> lined || g != "liner", v) for (k,v) in TUNNEL_REGIONS)
    if haskey(d, "regions")
        rd = d["regions"]
        rd isa AbstractDict || perr("problem.regions must be an object")
        for (r, gs) in rd
            r in keys(TUNNEL_REGIONS) || perr("regions: unknown region \"", r, "\" (tunnel_mesh defines interior, layer, exterior, pml)")
            gs isa AbstractVector && all(g -> g isa AbstractString && g in TUNNEL_GROUPS, gs) ||
                perr("regions.", r, " must be a list of element groups (", join(TUNNEL_GROUPS, ", "), ")")
            sort(String.(gs)) == sort(regions[r]) || perr("regions.",r,": tunnel_mesh fixes this assignment; requested override is unsupported")
        end
    end
    # boundary conditions
    bd = getreq(d, "bcs", "problem")
    bd isa AbstractVector || perr("problem.bcs must be a list")
    bcs = [parse_bc(b, i) for (i, b) in enumerate(bd)]
    count(b -> b.type === :dirichlet && b.set == "outer", bcs) == 1 || perr("bcs: exactly one homogeneous outer condition is required")
    for s in ("surface", "wall")
        n = count(b -> b.type in (:sealed, :drained, :leaky) && b.set == s, bcs)
        n <= 1 || perr("bcs: more than one hydraulic condition on \"", s, "\"")
        n == 0 && soil isa Biot && perr("bcs: the soil is a Biot material; a hydraulic condition (sealed or drained) is required on \"", s, "\"")
    end
    nint = count(b -> b.type in (:bonded, :slip), bcs)
    nint <= 1 || perr("bcs: more than one interface condition on \"liner_outer\"")
    nint == 1 && !lined && perr("bcs: interface condition given but the mesh has no liner (params.tl = 0)")
    for s in ("liner_outer", "liner_inner")
        any(b -> b.set == s && b.type in (:sealed, :drained, :leaky, :dirichlet), bcs) && perr("bcs: no ", s, " conditions other than bonded/slip are available")
    end
    # loading, pml, analysis, solver
    loading = parse_loading(getreq(d, "loading", "problem"), "loading")
    si = findfirst(b -> b.type in (:sealed,:drained) && b.set == "surface", bcs)
    si === nothing || bcs[si].type == loading.incident.hydraulic || perr("loading.incident.hydraulic must match the surface boundary condition")
    any(b -> b.type === :leaky, bcs) && !(soil isa Biot && !pressure_free(soil)) && perr("bcs: the leaky wall needs a Biot soil with finite M")
    pml = parse_pml(getreq(d, "pml", "problem"), "pml")
    for (name,value,expected) in (("x0",pml.x0,mesh.params[:Lx]),("y0",pml.y0,-mesh.params[:Ly]),("L",pml.L,mesh.params[:Lpml]))
        value === nothing || value == expected || perr("pml.",name," must match the generated PML box (",expected,")")
    end
    analysis = parse_analysis(getreq(d, "analysis", "problem"), "analysis")
    analysis.key === :lambda_over_R && mesh.params[:R] == 0 && perr("analysis.lambda_over_R needs a tunnel (params.R > 0)")
    solver = parse_solver(get(d, "solver", nothing), "solver")
    soil=with_inertia(soil,solver.inertia);materials[assign["soil"]]=soil
    if solver.q8
        soil isa Biot || perr("solver.q8: the equal-order mode needs a Biot soil")
        pressure_free(soil) && perr("solver.q8: the equal-order element needs a finite Biot modulus (M > 0)")
        soil.tau == 1 || perr("solver.q8: the equal-order element has no tortuosity (tau = 1)")
    end
    solver.wall_constraint === :weak && !(soil isa Biot) && perr("solver.wall_constraint = weak needs a Biot soil")
    # outputs
    outputs = if haskey(d, "outputs")
        od = d["outputs"]
        od isa AbstractVector || perr("problem.outputs must be a list")
        OutputSpec[parse_output(o, i, lined) for (i, o) in enumerate(od)]
    else
        default_outputs(lined)
    end
    length(unique(o.file for o in outputs)) == length(outputs) || perr("outputs: duplicate filenames")
    meta = haskey(d, "meta") ? (d["meta"] isa AbstractDict ? d["meta"] : perr("problem.meta must be an object")) : Dict{String,Any}()
    Problem(PROBLEM_SCHEMA, mesh, materials, assign, regions, bcs, loading, pml, analysis, solver, outputs, meta)
end

# ---------------------------------------------------------------------------------------------------------------------
# Derived quantities used by solve / outputs

soil_material(prob::Problem) = prob.materials[prob.assign["soil"]]
liner_material(prob::Problem) = haskey(prob.assign, "liner") ? prob.materials[prob.assign["liner"]] : nothing
is_lined(prob::Problem) = get(prob.mesh.params, :tl, 0.0) > 0
tunnel_R(prob::Problem) = Float64(prob.mesh.params[:R])
tunnel_h(prob::Problem) = Float64(prob.mesh.params[:h])

"Keyword arguments for `tunnel_mesh` (also the `meshkw` of `run_tunnel`)."
mesh_kwargs(prob::Problem) = (; (k => v for (k, v) in prob.mesh.params)...)

"Hydraulic condition (:sealed / :drained) on a set; defaults to :sealed when the soil has no pressure (ignored then)."
function hydraulic_bc(prob::Problem, set::AbstractString)
    i = findfirst(b -> b.type in (:sealed, :drained, :leaky) && b.set == set, prob.bcs)
    i === nothing ? :sealed : prob.bcs[i].type
end
"Leakance k_l/t_l [1/s] of a leaky wall, `nothing` for the impermeable / free-draining conditions."
function wall_leakance(prob::Problem)
    i = findfirst(b -> b.type === :leaky && b.set == "wall", prob.bcs)
    i === nothing ? nothing : Float64(prob.bcs[i].data["leakance"])
end
"Soil-liner interface: :bonded (default) or :slip."
function interface_type(prob::Problem)
    i = findfirst(b -> b.type in (:bonded, :slip), prob.bcs)
    i === nothing ? :bonded : prob.bcs[i].type
end

"Incident amplitude ux0 = U_x(0,0): explicit, or the TUST A = 1 normalisation for the given mode and the soil's nu."
function resolve_ux0(prob::Problem)
    s = prob.loading.incident
    s.ux0_mode == "explicit" && return s.ux0
    nu = s.nu_ref === nothing ? soil_material(prob).nu : s.nu_ref
    tust_ux0(s.ux0_mode == "tust_drained" ? :drained : :undrained, nu)[1]
end

"Angular frequency of the analysis (omega_for_k with the incident hydraulic condition for k-type specifications)."
function analysis_omega(prob::Problem)
    a = prob.analysis; soil = soil_material(prob)
    a.key === :omega && return a.value
    a.key === :f && return 2pi * a.value
    k = a.key === :k ? a.value : a.key === :lambda ? 2pi / a.value : 2pi / (a.value * tunnel_R(prob))
    omega_for_k(soil, k; hydraulic=prob.loading.incident.hydraulic)
end

"PML of the problem for the real wavenumber k (design_pml unless beta is given); box from the generator when omitted."
function build_pml(prob::Problem, k::Real)
    s = prob.pml; p = prob.mesh.params
    x0 = s.x0 === nothing ? Float64(p[:Lx]) : s.x0
    y0 = s.y0 === nothing ? -Float64(p[:Ly]) : s.y0
    L = s.L === nothing ? Float64(p[:Lpml]) : s.L
    s.beta === nothing || return PML(x0, y0, L, L, s.beta, s.m)
    R=tunnel_R(prob)
    design_pml(x0=x0, y0=y0, L=L, k=k, xref=s.xref === nothing ? x0 : s.xref,
        attenuation=s.attenuation, reach=s.reach, m=s.m, R=R>0 ? R : nothing)
end

pressure_scale(prob::Problem) = prob.solver.pressure_scale == "G" ? soil_material(prob).G : Float64(prob.solver.pressure_scale)

# ---------------------------------------------------------------------------------------------------------------------
# Serialisation

material_dict(m::Biot) = begin
    d = Dict{String,Any}("type" => "Biot", "G" => m.G, "nu" => m.nu, "n" => m.n, "rho_s" => m.rho_s, "rho_f" => m.rho_f,
                         "alpha" => m.alpha, "kD" => m.kD, "g" => m.g, "tau" => m.tau)
    isinf(m.invM) ? (d["M"] = 0.0) : (d["invM"] = m.invM)
    dynamic_drag(m) && (d["drag_model"] = string(m.drag_model); d["MJ"] = m.MJ)
    d
end
material_dict(m::Elastic) = Dict{String,Any}("type" => "Elastic", "G" => m.G, "nu" => m.nu, "rho" => m.rho)

function bc_dict(b::BC)
    d = Dict{String,Any}("type" => string(b.type), "set" => b.set)
    merge!(d, b.data)
end

function output_dict(o::OutputSpec)
    d = Dict{String,Any}("type" => string(o.type), "file" => o.file)
    for (k, v) in o.options
        d[k] = k == "points" ? [[p[1], p[2]] for p in v] : v
    end
    d
end

"Problem as a plain Dict (the JSON schema), presets and defaults expanded."
function Base.Dict(prob::Problem)
    inc = prob.loading.incident
    incd = Dict{String,Any}("type" => string(inc.type), "hydraulic" => string(inc.hydraulic),
                            "ux0" => inc.ux0_mode == "explicit" ? cplx_out(inc.ux0) : inc.ux0_mode)
    inc.nu_ref === nothing || (incd["nu_ref"] = inc.nu_ref)
    pml = Dict{String,Any}("attenuation" => prob.pml.attenuation, "reach" => prob.pml.reach, "m" => prob.pml.m)
    for (k, v) in (("x0", prob.pml.x0), ("y0", prob.pml.y0), ("L", prob.pml.L), ("xref", prob.pml.xref))
        v === nothing || (pml[k] = v)
    end
    prob.pml.beta === nothing || (pml["beta"] = cplx_out(prob.pml.beta))
    s = prob.solver
    Dict{String,Any}(
        "schema" => prob.schema,
        "meta" => prob.meta,
        "mesh" => Dict{String,Any}("generator" => prob.mesh.generator, "params" => Dict{String,Any}(string(k) => v for (k, v) in prob.mesh.params)),
        "materials" => Dict{String,Any}(k => material_dict(v) for (k, v) in prob.materials),
        "assign" => Dict{String,Any}(prob.assign),
        "regions" => Dict{String,Any}(prob.regions),
        "bcs" => Any[bc_dict(b) for b in prob.bcs],
        "loading" => Dict{String,Any}("type" => string(prob.loading.type), "incident" => incd),
        "pml" => pml,
        "analysis" => Dict{String,Any}("type" => string(prob.analysis.type), string(prob.analysis.key) => prob.analysis.value),
        "solver" => Dict{String,Any}("backend" => string(s.backend), "refine" => s.refine, "pressure_scale" => s.pressure_scale,
                                     "nq" => s.nq, "wall_constraint" => string(s.wall_constraint), "q8" => s.q8, "inertia" => string(s.inertia)),
        "outputs" => Any[output_dict(o) for o in prob.outputs])
end

"JSON text of the problem (round-trips through `Problem`)."
function to_json(prob::Problem; pretty::Bool=true)
    d = Dict(prob)
    pretty ? sprint(io -> JSON3.pretty(io, JSON3.write(d))) : JSON3.write(d)
end
to_json(io::IO, prob::Problem; kw...) = print(io, to_json(prob; kw...))
"Write the problem to a JSON file."
write_problem(path::AbstractString, prob::Problem) = open(io -> to_json(io, prob), path, "w")

"Material summary for reports."
function material_summary(name, m)
    d = material_dict(m)
    d["name"] = name
    if m isa Biot
        d["pressure_free"] = pressure_free(m)
        d["omega_c"] = m.n * m.g / (m.kD * m.tau)
        d["c_h"] = diffusivity(m)
    end
    d
end

"""
    validate_problem(prob) -> Dict

Builds the mesh of a parsed problem (constructor validation already passed) and returns a report: mesh statistics,
frequency, wavenumber and regime numbers. No linear solve.
"""
function validate_problem(prob::Problem)
    soil = soil_material(prob)
    omega = analysis_omega(prob)
    inc = rayleigh(soil, omega; hydraulic=prob.loading.incident.hydraulic, ux0=resolve_ux0(prob))
    mesh = tunnel_mesh(; slip=(interface_type(prob) === :slip), mesh_kwargs(prob)...)
    rep = mesh_report(mesh)
    k = real(inc.k)
    d = Dict{String,Any}("ok" => true, "schema" => prob.schema, "omega" => omega, "f_Hz" => omega / 2pi, "k" => cplx_out(inc.k),
                         "wavelength" => 2pi / k, "ux0" => cplx_out(ux0_or(inc)), "rayleigh_residual" => inc.residual,
                         "lined" => is_lined(prob), "interface" => string(interface_type(prob)),
                         "hydraulic" => Dict("surface" => string(hydraulic_bc(prob, "surface")), "wall" => string(hydraulic_bc(prob, "wall")),
                                             "incident" => string(prob.loading.incident.hydraulic)),
                         "mesh" => Dict("nodes" => rep.nodes, "elements" => rep.elements, "hmin" => rep.hmin, "hmax" => rep.hmax,
                                        "min_jacobian_ratio" => rep.min_jacobian_ratio, "max_aspect" => rep.max_aspect,
                                        "regions" => Dict(string(r) => c for (r, c) in rep.counts),
                                        "elements_per_wavelength_hmax" => 2pi / k / rep.hmax),
                         "pml" => let p = build_pml(prob, k); Dict("x0" => p.x0, "y0" => p.y0, "L" => p.Lx, "beta" => cplx_out(p.beta), "m" => p.m) end,
                         "materials" => Dict(n => material_summary(n, m) for (n, m) in prob.materials))
    poro = soil isa Biot && !pressure_free(soil)
    d["resolved_hydraulics"] = Dict("applied_surface" => poro ? string(hydraulic_bc(prob,"surface")) : "pressure_free",
        "applied_wall" => poro ? string(hydraulic_bc(prob,"wall")) : "pressure_free",
        "relative_normal_constraint" => poro && any(hydraulic_bc(prob,s) === :sealed for s in ("surface","wall")))
    if soil isa Biot && tunnel_R(prob) > 0
        rg = regime(soil, omega, tunnel_R(prob), 2pi / k)
        d["regime"] = Dict(string(kk) => v for (kk, v) in pairs(rg))
    end
    d
end
# amplitude actually used by the incident wave: U_x(0,0) = sum of the mode amplitudes' x components
ux0_or(inc::PlaneWave) = sum(u[1] for u in inc.U)
