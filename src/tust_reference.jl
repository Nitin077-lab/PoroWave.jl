# Analytical quasi-static reference of the checks G3, G5, G6, G7, G9, G10 and G72 (the Rayleigh-wave closed-form
# solution, program TUSTRevised.jl).
#
# Two modes:
#  - live: the analytical program is found at ENV["TUST_PATH"] (default: the folder layout of the development
#    machines). With ENV["POROWAVE_TUST_RECORD"] = <file>, every reference evaluation is also written to <file>.
#  - recorded: the analytical program is absent (public source tree). The reference values are read from
#    test/oracles/tust_recorded.json, which holds the exact outputs (round-trip Float64) of the live program for every
#    evaluation made by the checks. An evaluation with arguments that were not recorded is an error, never a silent
#    approximation.
# The checks give bitwise the same results in both modes.
using SHA, JSON3

const TUST_PATH = get(ENV, "TUST_PATH", normpath(joinpath(@__DIR__, "..", "..", "..", "revised_solution", "julia", "TUSTRevised.jl")))
const TUST_LIVE = isfile(TUST_PATH)
const TUST_RECORDED_FILE = joinpath(@__DIR__, "..", "test", "oracles", "tust_recorded.json")
if TUST_LIVE
    isdefined(Main, :TUSTRevised) || Base.include(Main, TUST_PATH)
end
TUST_LIVE || isfile(TUST_RECORDED_FILE) ||
    error("analytical reference not available: neither TUSTRevised.jl (ENV[\"TUST_PATH\"]) nor $TUST_RECORDED_FILE")
"The analytical program (live mode only)."
tust_program() = Main.TUSTRevised

# exact JSON encoding of the reference outputs (Float64 printed round-trip; Inf and NaN as strings)
tust_enc(x::Float64) = isfinite(x) ? x : Dict("f" => string(x))
tust_enc(x::Union{Bool,String}) = x
tust_enc(x::Int) = Dict("i" => x)
tust_enc(x::Complex) = Dict("c" => [tust_enc(Float64(real(x))), tust_enc(Float64(imag(x)))])
tust_enc(x::Symbol) = Dict("s" => string(x))
tust_enc(x::NamedTuple) = Dict("nt" => [[string(k), tust_enc(v)] for (k, v) in pairs(x)])
tust_enc(x::AbstractDict) = Dict("d" => [[tust_enc(k), tust_enc(v)] for (k, v) in x])
tust_enc(x::AbstractVector) = Dict("v" => [tust_enc(v) for v in x])
tust_enc(x::Tuple) = Dict("t" => [tust_enc(v) for v in x])
function tust_dec(x)
    x isa Bool && return x
    x isa Number && return Float64(x)                  # untagged numbers are Float64 (integers carry the tag "i")
    x isa AbstractString && return String(x)
    k = only(keys(x))
    k === :f && return parse(Float64, x.f)
    k === :i && return Int(x.i)
    k === :c && return complex(tust_dec(x.c[1]), tust_dec(x.c[2]))
    k === :s && return Symbol(x.s)
    k === :nt && return NamedTuple{Tuple(Symbol(String(p[1])) for p in x.nt)}(Tuple(tust_dec(p[2]) for p in x.nt))
    k === :d && return Dict(tust_dec(p[1]) => tust_dec(p[2]) for p in x.d)
    k === :v && return map(tust_dec, collect(x.v))
    k === :t && return Tuple(tust_dec(v) for v in x.t)
    error("tust_recorded.json: unknown entry $k")
end

"Key of one reference evaluation: function name, positional arguments and sorted keywords (exact reprs)."
tust_key(name, args, kw) = bytes2hex(sha256(string(name, "|", join(map(repr, args), ","), "|",
    join([string(k, "=", repr(v)) for (k, v) in sort(collect(pairs(kw)); by=first)], ","))))

const TUST_TABLE = Ref{Union{Nothing,Dict{String,Any}}}(nothing)
function tust_table()
    if TUST_TABLE[] === nothing
        rec = JSON3.read(read(TUST_RECORDED_FILE, String))
        TUST_TABLE[] = Dict{String,Any}(String(k) => v for (k, v) in pairs(rec.entries))
    end
    TUST_TABLE[]
end
function tust_record!(key, name, value)
    file = ENV["POROWAVE_TUST_RECORD"]
    rec = isfile(file) ? Dict{String,Any}(String(k) => v for (k, v) in pairs(JSON3.read(read(file, String)).entries)) :
          Dict{String,Any}()
    rec[key] = Dict("name" => string(name), "value" => tust_enc(value))
    open(io -> JSON3.write(io, Dict("format" => "PoroWave analytical reference record 1", "entries" => rec)), file, "w")
end

"Evaluate (live) or look up (recorded) one analytical reference value."
function tust_cached(f, name::Symbol, args...; kw...)
    key = tust_key(name, args, kw)
    if TUST_LIVE
        value = f(args...; kw...)
        haskey(ENV, "POROWAVE_TUST_RECORD") && tust_record!(key, name, value)
        return value
    end
    tab = tust_table()
    haskey(tab, key) || error("analytical reference $name$(args) was not recorded (test/oracles/tust_recorded.json)")
    tust_dec(tab[key].value)
end

"TUST wall fields (normal and shear families) at angles th: stt, stt_eff, p, ur (A, AkG units) and Delta d / (A k R)."
tust_wall(mode::Symbol, nu, hd, kro, th; load=:complete) =
    tust_cached(tust_wall_live, :tust_wall, mode, nu, hd, kro, th; load)
function tust_wall_live(mode::Symbol, nu, hd, kro, th; load=:complete)
    TR = tust_program()
    c = TR.Case(mode, nu, hd, kro)
    out = Dict{Symbol,Any}()
    for br in (:normal, :shear)
        s = TR.solve_branch(c, br; basis=:single, load=load)
        wf = TR.wall_fields(s, th)
        ur = [w.ur for w in wf]
        n = length(th)
        dd = [ur[i] + ur[mod1(i + n ÷ 2, n)] for i in 1:n] ./ kro
        out[br] = (stt=[w.stt for w in wf], stt_eff=[w.stt_eff for w in wf], p=[w.p for w in wf], ur=ur, dd=dd)
    end
    out
end

"Kirsch deep-opening closed form (TUSTRevised.deep_wall): hoop and u_r (strain+hole) per family."
tust_deep(mode::Symbol, nu, hd, kro, th) = tust_cached(tust_deep_live, :tust_deep, mode, nu, hd, kro, th)
function tust_deep_live(mode::Symbol, nu, hd, kro, th)
    TR = tust_program()
    c = TR.Case(mode, nu, hd, kro)
    Dict(br => TR.deep_wall(c, br, th) for br in (:normal, :shear))
end

"Incident field (TUSTRevised.incident) of the case (mode, nu, hd, kro) at (x, y) / r_o and phase."
tust_incident(mode::Symbol, nu, hd, kro, x, y, phase) =
    tust_cached(tust_incident_live, :tust_incident, mode, nu, hd, kro, x, y, phase)
tust_incident_live(mode, nu, hd, kro, x, y, phase) =
    (TR = tust_program(); TR.incident(TR.Case(mode, nu, hd, kro), x, y, phase))

"Phase of the family br (TUSTRevised.branch_phase)."
tust_branch_phase(mode::Symbol, nu, hd, kro, br::Symbol) =
    tust_cached(tust_branch_phase_live, :tust_branch_phase, mode, nu, hd, kro, br)
tust_branch_phase_live(mode, nu, hd, kro, br) = (TR = tust_program(); TR.branch_phase(TR.Case(mode, nu, hd, kro), br))
