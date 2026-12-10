# Field data for the paper figures: solves the lined-tunnel cases with the solver and samples every element on an
# n x n sub-grid of its parent square, so the plots follow the curved Q9 geometry. Exterior and PML values are
# scattered fields; the incident field is added there for the total field, as in `fields_at`. Writes one
# Serialization file per case (plotting reads these files: scripts/paper/plot_fields.jl).
# Run from the repository root:  julia --project=. -t 8 scripts/paper/run_fields.jl OUTDIR [case ...]
using PoroWave, Serialization, LinearAlgebra, Printf
const P = PoroWave

const R = 2.0
base = production_material()
const ED = 2base.G * (1 + base.nu)
const LINER = Elastic(E=100ED, nu=0.2, rho=2500.0)                       # E_l/E_d = 100, t/R = 0.05 (as the chi sweep)
const UX0 = first(P.tust_ux0(:undrained, 0.3))

meshkw(; hR, Nth, dr, hmax, Lpml_R=20) = (R=R, h=hR * R, Nth=Nth, hmax=hmax, a=10R, d=hR * R + 10R, Lx=20R, Ly=hR * R + 20R,
                                         Lpml=Lpml_R * R, Npml=10, dr_wall=dr, tl=0.05R, Nl=4)

"Case definitions: regime cases at lambda/R = 100 (quasi-static near field) and a wave case at lambda/R = 10."
const CASES = Dict(
    "undrained"   => (kD=1e-7, LR=100.0, hR=2.0, wall=:sealed,  surface=:sealed, window=(-4R, 4R, -2.0R - 3R, 0.0)),
    "transition"  => (kD=1e-4, LR=100.0, hR=2.0, wall=:sealed,  surface=:sealed, window=(-4R, 4R, -2.0R - 3R, 0.0)),
    "drained"     => (kD=1e-3, LR=100.0, hR=2.0, wall=:sealed,  surface=:sealed, window=(-4R, 4R, -2.0R - 3R, 0.0)),
    "transition_drainingwall" => (kD=1e-4, LR=100.0, hR=2.0, wall=:drained, surface=:sealed, window=(-4R, 4R, -2.0R - 3R, 0.0)),
    "wave"        => (kD=1e-5, LR=10.0,  hR=2.0, wall=:sealed,  surface=:sealed, window=(-Inf, Inf, -Inf, Inf)),
)

"Sample element e on an n x n grid; returns vertices, local triangles and field values."
function sample_element(res, inc, e, n; total=true)
    mesh = res.mesh; m = res.mats[mesh.mat[e]]
    Xe = mesh.X[:, mesh.E[:, e]]; ue = P.local_solution(res.dm, mesh, res.x, e, m)
    reg = mesh.region[e]; addinc = total && reg in (:exterior, :pml)
    s = range(-1, 1; length=n)
    V = Vector{NTuple{2,Float64}}(undef, n * n); F = Matrix{ComplexF64}(undef, n * n, 6)   # p, Ux, Uy, sxx, syy, sxy
    S = Matrix{ComplexF64}(undef, n * n, 3)                                                # scattered/FE-raw p, Ux, Uy
    I = Matrix{ComplexF64}(undef, n * n, 6)                                                # incident p, Ux, Uy, sxx, syy, sxy
    Wm = Matrix{ComplexF64}(undef, n * n, 2)                                               # fluid displacement W (absolute, total); relative w = n (W - U)
    for (jj, eta) in enumerate(s), (ii, xi) in enumerate(s)
        f = P.point_fields(Xe, m, ue, xi, eta; ps=res.ps)
        k = (jj - 1) * n + ii
        V[k] = (f.x, f.y)
        U, p, st, Wv = f.U, f.p, f.st, f.W
        S[k, :] = [p, U[1], U[2]]
        fi = P.field(inc, f.x, f.y)
        I[k, :] = [fi.p, fi.U[1], fi.U[2], fi.st[1], fi.st[2], fi.st[3]]
        if addinc
            U = U .+ fi.U; p = p + fi.p; st = st .+ fi.st; Wv = Wv .+ fi.W
        end
        Wm[k, :] = [Wv[1], Wv[2]]
        F[k, :] = [p, U[1], U[2], st[1], st[2], st[3]]
    end
    T = NTuple{3,Int}[]
    for jj in 1:n-1, ii in 1:n-1
        a = (jj - 1) * n + ii; b = a + 1; c = a + n; d = c + 1
        push!(T, (a, b, d), (a, d, c))
    end
    (; V, T, F, S, I, W=Wm, region=reg, mat=mesh.mat[e])
end

function run_case(name, c; nsub=6)
    soil = production_material(kD=c.kD); k = 2pi / (c.LR * R)
    w = omega_for_k(soil, k; hydraulic=c.surface); inc = rayleigh(soil, w; ux0=UX0, hydraulic=c.surface)
    rg = regime(soil, w, R, c.LR * R)
    dr = min(R / 200, rg.delta / 5)
    hmax = min(5.0, c.LR * R / 12)
    mk = meshkw(; hR=c.hR, Nth=128, dr, hmax)
    # real stretch only for long (quasi-static) waves; it corrupts short waves (L_w/R = 10: solution-verification study)
    pml = design_pml(x0=mk.Lx, y0=-mk.Ly, L=mk.Lpml, k=k, xref=mk.Lx, reach=c.LR >= 100 ? 30.0 : 0.0)
    t0 = time()
    res = P.run_tunnel(soil=soil, liner=LINER, omega=w, inc=inc, meshkw=mk, pml=pml, hyd_surface=c.surface, hyd_wall=c.wall, verbose=false)
    tsolve = time() - t0
    x0, x1, y0, y1 = c.window
    els = [e for e in axes(res.mesh.E, 2) if begin
        Xe = res.mesh.X[:, res.mesh.E[:, e]]
        maximum(Xe[1, :]) >= x0 && minimum(Xe[1, :]) <= x1 && maximum(Xe[2, :]) >= y0 && minimum(Xe[2, :]) <= y1
    end]
    n = isinf(x0) ? 4 : nsub
    parts = Vector{Any}(undef, length(els))
    Threads.@threads for j in eachindex(els)
        parts[j] = sample_element(res, inc, els[j], n)
    end
    # liner centreline displacement and wall traces for the deformed-shape overlay and polar plots
    out = (; name, case=Dict(string(k) => v for (k, v) in pairs(c)), omega=w, k, regime=Dict(string(k) => v for (k, v) in pairs(rg)), ndof=res.ndof, solve_s=tsolve, AkG=k * soil.G * abs(UX0),
           wall=Dict(string(k) => v for (k, v) in pairs(res.wall)), liner=Dict(string(k) => v for (k, v) in pairs(res.liner)), R, h=c.hR * R, tl=0.05R,
           corners=[res.mesh.X[:, res.mesh.E[1:4, e]] for e in axes(res.mesh.E, 2)],
           edges=[res.mesh.X[:, res.mesh.E[[1, 5, 2, 6, 3, 7, 4, 8, 1], e]] for e in axes(res.mesh.E, 2)],
           region=res.mesh.region, mat=res.mesh.mat, parts)
    out
end

function main()
    outdir = ARGS[1]; mkpath(outdir)
    names = length(ARGS) > 1 ? ARGS[2:end] : sort(collect(keys(CASES)))
    for nm in names
        path = joinpath(outdir, nm * ".jls")
        isfile(path) && (println("skip existing ", path); continue)
        r = run_case(nm, CASES[nm])
        serialize(path, r)
        @printf("%-26s dofs %8d  solve %6.1f s  chi_R %.2e  delta/R %.3e  omega/omega_c %.2e\n", nm, r.ndof, r.solve_s,
                r.regime["chi_R"], r.regime["delta_over_R"], r.regime["omega_over_omegac"])
    end
end
main()
