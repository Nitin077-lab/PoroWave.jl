# Science-readiness sweep across the drainage regime (no analytical reference exists here; the check is self-convergence):
# lined tunnel (E_l/E_d = 100, t/R = 0.05, bonded, impermeable), production soil with k_D = 1e-7 .. 1e-3 m/s
# (chi_R ~ 3e-4 .. 3, delta/R 0.016 .. 1.6), h/R = 2, lambda/R = 100, sealed surface. Two meshes per case (wall element
# <= delta/5 and <= delta/10). Reports the change of N, M, wall p, hoop stress and Delta d between the meshes, and the wall
# pressure relative to the ideal-undrained value. Writes results/chi_sweep/chi_sweep.json and chi_sweep.md.
# Run: julia --project=. scripts/chi_sweep.jl   (~15 min)
using PoroWave, LinearAlgebra, Printf, JSON3
const P = PoroWave
const OUT = joinpath(@__DIR__, "..", "results", "chi_sweep"); mkpath(OUT)

R = 2.0; hR = 2.0; h = hR * R; LR = 100.0; k = 2pi / (LR * R)
base = production_material()
Ed = 2base.G * (1 + base.nu)
liner = Elastic(E=100Ed, nu=0.2, rho=2500.0)
ux0, _ = P.tust_ux0(:undrained, 0.3)
meshkw(Nth, dr) = (R=R, h=h, Nth=Nth, hmax=5.0, a=10R, d=h + 10R, Lx=20R, Ly=h + 20R, Lpml=20R, Npml=10, dr_wall=dr, tl=0.05R, Nl=4)
const NC = 256
thc = [2pi * (j - 1) / NC for j in 1:NC]
function trig(v, th0)
    n = length(v); ns = -n÷2+1:n÷2
    c = Dict(m => sum(v[j] * cis(-m * (th0 + 2pi * (j - 1) / n)) for j in 1:n) / n for m in ns)
    [sum(c[m] * cis(m * t) for m in ns) for t in thc]
end
relchange(a, b) = maximum(abs.(a .- b)) / maximum(abs.(b))

function solve_case(soil, w, inc, Nth, dr)
    mk = meshkw(Nth, dr)
    pml = design_pml(x0=mk.Lx, y0=-mk.Ly, L=mk.Lpml, k=k, xref=mk.Lx)
    res = P.run_tunnel(soil=soil, liner=liner, omega=w, inc=inc, meshkw=mk, pml=pml, hyd_surface=:sealed, hyd_wall=:sealed, verbose=false)
    wf = res.wall; lf = res.liner; AkG = k * soil.G
    (; dofs=res.ndof, solve_s=res.times.solve,
       stt=trig(wf.stt ./ AkG, wf.theta[1]), p=trig(wf.p ./ AkG, wf.theta[1]), dd=trig(P.diametral(wf.ur) ./ (k * R), wf.theta[1]),
       N=trig(lf.N ./ (AkG * R), lf.theta[1]), M=trig(lf.M ./ (AkG * R^2), lf.theta[1]))
end

# ideal-undrained reference run (same mesh rule) for the wall-pressure ratio
rows = Dict{String,Any}(); md = String[]
push!(md, "| k_D (m/s) | omega/omega_c | chi_R | delta/R | dofs (fine) | dN | dM | d p_wall | d stt | d Delta d | p_wall / p_undrained | N / N_undrained |", "|---|---|---|---|---|---|---|---|---|---|---|---|")
und = Biot(G=base.G, nu=base.nu, n=base.n, rho_s=base.rho_s, rho_f=base.rho_f, alpha=1.0, invM=0.0, kD=1e-12)
wu = omega_for_k(und, k; hydraulic=:sealed); incu = rayleigh(und, wu; ux0=ux0, hydraulic=:sealed)
ref = solve_case(und, wu, incu, 192, R / 400)
pref = maximum(abs.(ref.p)); Nref = maximum(abs.(ref.N))
for kD in (1e-7, 1e-6, 1e-5, 1e-4, 1e-3)
    soil = production_material(kD=kD)
    w = omega_for_k(soil, k; hydraulic=:sealed); inc = rayleigh(soil, w; ux0=ux0, hydraulic=:sealed)
    rg = regime(soil, w, R, LR * R); delta = rg.delta
    c1 = solve_case(soil, w, inc, 128, min(R / 200, delta / 5))
    c2 = solve_case(soil, w, inc, 192, min(R / 400, delta / 10))
    d = Dict("kD" => kD, "omega_over_omegac" => rg.omega_over_omegac, "chi_R" => rg.chi_R, "delta_over_R" => rg.delta_over_R,
             "dofs" => [c1.dofs, c2.dofs], "solve_s" => [c1.solve_s, c2.solve_s],
             "change_N" => relchange(c1.N, c2.N), "change_M" => relchange(c1.M, c2.M), "change_p" => relchange(c1.p, c2.p),
             "change_stt" => relchange(c1.stt, c2.stt), "change_dd" => relchange(c1.dd, c2.dd),
             "p_over_undrained" => maximum(abs.(c2.p)) / pref, "N_over_undrained" => maximum(abs.(c2.N)) / Nref,
             "peak_N" => maximum(abs.(c2.N)), "peak_M" => maximum(abs.(c2.M)), "peak_p" => maximum(abs.(c2.p)), "peak_dd" => maximum(abs.(c2.dd)))
    rows[@sprintf("kD_%.0e", kD)] = d
    line = @sprintf("| %.0e | %.1e | %.2e | %.3f | %d | %.1e | %.1e | %.1e | %.1e | %.1e | %.3f | %.4f |", kD, rg.omega_over_omegac, rg.chi_R, rg.delta_over_R,
                    c2.dofs, d["change_N"], d["change_M"], d["change_p"], d["change_stt"], d["change_dd"], d["p_over_undrained"], d["N_over_undrained"])
    push!(md, line); println(line)
end
rows["undrained_reference"] = Dict("peak_p" => pref, "peak_N" => Nref, "dofs" => ref.dofs)
open(joinpath(OUT, "chi_sweep.json"), "w") do io; JSON3.pretty(io, rows); end
open(joinpath(OUT, "chi_sweep.md"), "w") do io
    println(io, "# Drainage-regime sweep, lined production soil, h/R = 2, lambda/R = 100 (11 Oct 2026)\n")
    println(io, "Changes = max|medium - fine| / max|fine| of the envelope (wall element <= delta/5 vs delta/10, Nth 128 vs 192).\n")
    foreach(l -> println(io, l), md)
end
println("done")
