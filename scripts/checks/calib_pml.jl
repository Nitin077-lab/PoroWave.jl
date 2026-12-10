# Calibration of the boundary-zone resolution rule of check_model: error of the wall and liner response against the
# number of elements across the zone (reference: 64 elements), with the phase advance per element reported by the check.
using PoroWave, Printf, LinearAlgebra, JSON3; const P = PoroWave
soil = Biot(G=1e7, nu=0.3, n=0.35, rho_s=2650.0, rho_f=1000.0, alpha=0.95, M=1e8, kD=1e-3)
liner = Elastic(E=2.6e9, nu=0.2, rho=2500.0)
out = Any[]
for (f, hmax, kind) in ((0.7, 2.0, :SV), (3.0, 1.0, :SV), (3.0, 1.0, :fastP), (8.0, 0.5, :SV))
    w = 2pi * f
    mk(N) = (R=2.0, h=6.0, tl=0.2, Nl=2, Nth=32, Ls=3.0, dr_wall=0.05, gr=1.25, gout=1.25, hmax=hmax, a=8.0, d=12.0, Lx=16.0, Ly=20.0, Lpml=12.0, Npml=N)
    pml = P.design_body_pml(soil, w; x0=16.0, y0=-20.0, L=12.0, attenuation=10.0, reach=0.0, order=2)
    inc = P.vertical_body(soil, w; kind=kind, hydraulic=:sealed, amplitude=1e-4)
    run(N) = P.run_tunnel(; soil, liner, omega=w, inc, pml, meshkw=mk(N), ps=1e7, verbose=false, checks=:report)
    ref = run(64)
    err(a, b) = maximum(abs.(a .- b)) / maximum(abs.(b))
    for N in (2, 3, 4, 6, 8, 10, 12, 16, 20, 24, 32)
        r = run(N); c = r.model_check.boundary_zone.rows[1]
        e = (stt=err(r.wall.stt, ref.wall.stt), p=err(r.wall.p, ref.wall.p), M=err(r.liner.M, ref.liner.M), Nf=err(r.liner.N, ref.liner.N))
        @printf("f %.1f Hz %-5s N %2d  phase %.2f rad  need %3d | error stt %.1e  p %.1e  M %.1e  N %.1e\n", f, kind, N, c.phase_per_element, c.required_layers, e.stt, e.p, e.M, e.Nf)
        push!(out, Dict("f" => f, "kind" => string(kind), "N" => N, "phase" => c.phase_per_element, "stt" => e.stt, "p" => e.p, "M" => e.M, "thrust" => e.Nf))
        flush(stdout)
    end
end
open(joinpath(@__DIR__, "calib_pml.json"), "w") do io; JSON3.pretty(io, out); end
