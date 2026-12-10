# G8 Radial (n = 0) lined benchmark: full-space production soil, fast-P axisymmetric incident field,
# bonded elastic liner (E = 26 GPa, nu = 0.2, t = 0.1 m, R = 2 m), impermeable liner, 1 Hz,
# vs axisymmetric_liner_reference.py (mpmath, 50 digits). The FE outer ring r = 8 m carries the exact
# total U and W (Dirichlet); the mixed element gives p directly as a continuous Q1 field (no Gauss-point
# sampling). Errors in p and u_r are normalized by the induced (total - incident) field at the wall.
include(joinpath(@__DIR__, "common.jl"))

const AXREF = joinpath(RESULTS, "axisym_ref.json")
const PYEXE = REFERENCE_PYTHON
const RREF = ["2.0", "2.01", "2.05", "2.1", "2.2", "2.5", "3.0", "4.0", "6.0", "8.0"]
isfile(AXREF) || run(`$PYEXE -I $(joinpath(ROOT, "scripts", "axisym_ref.py")) $AXREF $RREF`)

function radial_run(ref; dr=0.01, Nl=4, Nth=32, Ro=8.0, g=1.15, hcap=0.4)
    mt = ref.material
    soil = Biot(G=mt.G, nu=mt.nu, n=mt.n, rho_s=mt.rho_s, rho_f=mt.rho_f, alpha=mt.alpha, M=mt.Q, kD=mt.k_Darcy, g=mt.g)
    liner = Elastic(E=ref.liner.E_Pa, nu=ref.liner.nu, rho=ref.liner.density_kg_m3)
    R = 2.0; t = 0.1
    rl = collect(range(R - t, R; length=Nl + 1))
    rs = R .+ cumsum(P.graded_steps(Ro - R, dr, g, hcap))
    radii = vcat(rl, rs)
    mats_id = vcat(fill(2, Nl), fill(1, length(rs)))
    mesh = polar_mesh(radii=radii, Nth=Nth, mats=mats_id)
    mats = Any[soil, liner]; dm = P.build_dofs(mesh, mats)
    c = P.Constraints()
    so = ref.soil[Symbol("8.0")]; ur = complex(so[1]...); wr = complex(so[2]...)
    for k in mesh.sets[:outer]
        th = atan(mesh.X[2, k], mesh.X[1, k])
        P.fixnode!(c, dm, k, (U=[ur * cos(th), ur * sin(th)], W=[wr * cos(th), wr * sin(th)], P=0.0))
    end
    iface = mesh.sets[Symbol("ring_$(Nl + 1)")]
    for k in iface
        th = atan(mesh.X[2, k], mesh.X[1, k]); P.seal!(c, k, cos(th), sin(th))
    end
    w = 2pi * ref.frequency
    A = P.assemble(mesh, dm, mats, w; ps=soil.G)
    T, gv = P.transformation(dm, c)
    x, nred = P.solve_constrained(A, zeros(ComplexF64, dm.n), T, gv)
    pw = [x[dm.P[k]] * soil.G for k in iface if dm.P[k] > 0]
    urw = [x[dm.U[1, k]] * cos(atan(mesh.X[2, k], mesh.X[1, k])) + x[dm.U[2, k]] * sin(atan(mesh.X[2, k], mesh.X[1, k])) for k in iface]
    rr = ring_resultants_polar(mesh, dm, mats, x)
    prof = Dict(s => begin
        r = parse(Float64, s); v = P.eval_points(mesh, dm, mats, x, [(r * cos(0.3), r * sin(0.3))]; ps=soil.G)[1]
        (p=v.p, ur=v.U[1] * cos(0.3) + v.U[2] * sin(0.3))
    end for s in RREF[1:end-1])
    (; p_wall=sum(pw) / length(pw), p_wall_spread=maximum(abs.(pw .- sum(pw) / length(pw))), ur_wall=sum(urw) / length(urw),
       N=sum(rr.N) / length(rr.N), N_spread=maximum(abs.(rr.N .- sum(rr.N) / length(rr.N))), M=sum(rr.M) / length(rr.M), prof, nred,
       nel=size(mesh.E, 2))
end
ring_resultants_polar(mesh, dm, mats, x) = P.ring_resultants(mesh, dm, mats, x; center=(0.0, 0.0))

g8 = Dict{String,Any}()
@testset "G8 radial lined benchmark" begin
    ref = JSON3.read(read(AXREF, String))
    c(v) = complex(v[1], v[2])
    pref = c(ref.soil[Symbol("2.0")][3]); pinc = c(ref.incident[Symbol("2.0")][3])
    uref = c(ref.soil[Symbol("2.0")][1]); uinc = c(ref.incident[Symbol("2.0")][1])
    Nref = c(ref.thrust); Mref = c(ref.moment)
    @printf("  reference: p_wall = %s Pa (incident %s, induced %.4g Pa), N = %s N/m, M = %s Nm/m\n", string(pref), string(pinc), abs(pref - pinc), string(Nref), string(Mref))
    rows = []
    for (dr, Nl) in ((0.04, 2), (0.02, 4), (0.01, 4), (0.005, 8))
        r = radial_run(ref; dr=dr, Nl=Nl)
        ep = abs(r.p_wall - pref) / abs(pref - pinc)
        eu = abs(r.ur_wall - uref) / abs(uref - uinc)
        eN = abs(r.N - Nref) / abs(Nref)
        eM = abs(r.M - Mref) / abs(Mref)
        eprof = maximum(abs(r.prof[s].p - c(ref.soil[Symbol(s)][3])) for s in RREF[1:end-1]) / abs(pref - pinc)
        push!(rows, Dict("dr_wall" => dr, "liner_layers" => Nl, "dofs" => r.nred, "elements" => r.nel, "p_wall_err_over_induced" => ep,
            "ur_wall_err_over_induced" => eu, "thrust_err_rel" => eN, "moment_err_rel" => eM, "p_profile_err_over_induced" => eprof,
            "p_wall_angular_spread_over_induced" => r.p_wall_spread / abs(pref - pinc), "p_wall" => r.p_wall, "N" => r.N))
        @printf("  dr=%.3f Nl=%d dofs %6d: p_wall err/induced %.2e  p(r) profile err/induced %.2e  u_r err/induced %.2e  N err %.2e  M err %.2e\n",
            dr, Nl, r.nred, ep, eprof, eu, eN, eM)
    end
    g8["refinement"] = rows
    g8["reference"] = Dict("p_wall" => pref, "p_incident_wall" => pinc, "thrust" => Nref, "moment" => Mref, "ur_wall" => uref)
    last = rows[end]
    @test last["p_wall_err_over_induced"] < 0.01 && last["thrust_err_rel"] < 0.01 && last["p_profile_err_over_induced"] < 0.01
    @test rows[3]["p_wall_err_over_induced"] < 0.01 && rows[3]["thrust_err_rel"] < 0.01
end
save_result("g8_radial", g8)
