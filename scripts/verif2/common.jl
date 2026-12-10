# Shared helpers for the second-round verification runs (deep tunnel, four-level GCI, PML rule).
using PoroWave, LinearAlgebra, JSON3, Printf
const P = PoroWave
const OUT = get(ENV, "VERIF2_OUT", joinpath(@__DIR__, "..", "..", "results", "verif2")); mkpath(OUT)
cz(z) = [real(z), imag(z)]
function save_json(name, data)
    p = joinpath(OUT, name); tmp = p * ".partial"
    open(tmp, "w") do io; JSON3.pretty(io, data); end; mv(tmp, p; force=true)
end
"Incident field translated vertically: field at mesh point (x, y) is the original field at (x, y + dy)."
struct Shifted{T}
    inc::T
    dy::Float64
    omega::Float64
    k::ComplexF64
end
Shifted(inc, dy) = Shifted(inc, Float64(dy), inc.omega, ComplexF64(inc.k))
P.field(s::Shifted, x, y) = P.field(s.inc, x, y + s.dy)
"Peak and L2 of a difference relative to a reference curve (same samples)."
function rel(a, b)
    d = a .- b
    (; peak=maximum(abs, d) / maximum(abs, b), L2=norm(d) / norm(b), absolute_peak=maximum(abs, d), reference_peak=maximum(abs, b))
end
rss_GB() = Sys.maxrss() / 2^30
