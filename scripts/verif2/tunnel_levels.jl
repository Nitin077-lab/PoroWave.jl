# Lined-tunnel mesh levels of porowave_paper/scripts/runs/richardson.jl, extended to half-integer levels.
include(joinpath(@__DIR__, "common.jl"))
const R = 2.0
const LINER = P.Elastic(E=100 * 2P.production_material().G * (1 + 0.3), nu=0.2, rho=2500.0)
const UX0 = first(P.tust_ux0(:undrained, 0.3))
r4(x) = 4 * round(Int, x / 4)
level(l) = (Nth=r4(48 * 2^(l - 1)), dr=R / (100 * 2^(l - 1)), hmax=6.0 / 2^(l - 1), Nl=round(Int, 2 * 2^(l - 1)),
            Npml=round(Int, 5 * 2^(l - 1)), gr=1.44^(1 / 2^(l - 1)), gout=1.5625^(1 / 2^(l - 1)))
const LEVELS = [1.0, 1.5, 2.0, 2.5, 3.0, 3.5]
const NC = 256
const THC = [2pi * (j - 1) / NC for j in 1:NC]
function trig(v, th0)
    n = length(v); ns = -n÷2+1:n÷2
    c = Dict(m => sum(v[j] * cis(-m * (th0 + 2pi * (j - 1) / n)) for j in 1:n) / n for m in ns)
    [sum(c[m] * cis(m * t) for m in ns) for t in THC]
end
function solve_level(kD, l; LR=100.0, hR=2.0, backend=:mumps, Npml=nothing, reach=30.0, kpml=nothing, dom=1.0)
    soil = P.production_material(kD=kD); k = 2pi / (LR * R)
    w = P.omega_for_k(soil, k; hydraulic=:sealed); inc = P.rayleigh(soil, w; ux0=UX0, hydraulic=:sealed)
    rg0 = P.regime(soil, w, R, LR * R)
    dr0 = min(R / 100, rg0.delta / 5)
    L = level(l); h = hR * R; s = 2^(l - 1)
    np = Npml === nothing ? L.Npml : Npml
    mk = (R=R, h=h, Nth=L.Nth, hmax=min(L.hmax, LR * R / 12 / s), a=10R, d=h + 10R, Lx=20R * dom, Ly=h + 20R * dom,
          Lpml=20R * dom, Npml=round(Int, np * dom), dr_wall=dr0 / s, tl=0.05R, Nl=L.Nl, gr=L.gr, gout=L.gout)
    # PML design wavenumber: the Rayleigh k (paper default) or a supplied one (k sensitivity)
    pml = P.design_pml(x0=mk.Lx, y0=-mk.Ly, L=mk.Lpml, k=kpml === nothing ? k : kpml, xref=mk.Lx, reach=reach, attenuation=10.0)
    GC.gc(); t0 = time()
    res = P.run_tunnel(soil=soil, liner=LINER, omega=w, inc=inc, meshkw=mk, pml=pml, hyd_surface=:sealed, hyd_wall=:sealed,
                       interface=:bonded, verbose=false, backend=backend)
    wf = res.wall; lf = res.liner; AkG = k * soil.G * abs(UX0)
    pinc = [P.field(inc, R * cos(t), -h + R * sin(t)).p for t in wf.theta]
    tr(v, th) = trig(v, th[1])
    curves = Dict("N" => tr(lf.N ./ (AkG * R), lf.theta), "M" => tr(lf.M ./ (AkG * R^2), lf.theta),
                  "p" => tr((wf.p .- pinc) ./ AkG, wf.theta), "dd" => tr(P.diametral(wf.ur) ./ (k * R * abs(UX0)), wf.theta))
    (; curves, raw=(N=lf.N, M=lf.M, p=wf.p, pinc, ur=wf.ur, wth=wf.theta, lth=lf.theta), soil, w, inc, pml, ndof=res.ndof, nel=size(res.mesh.E, 2), solve_s=res.times.solve, total_s=time() - t0, maxrss_GB=rss_GB(), mesh=mk)
end

