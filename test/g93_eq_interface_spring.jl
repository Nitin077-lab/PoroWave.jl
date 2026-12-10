# G93 ground-liner interface of finite stiffness in the earthquake model (fd_model(...; interface_stiffness=(k_n, k_s))),
# revision R1 (Dec 2026). Shallow lined tunnel in saturated sand, vertical SV at 2 Hz, sealed wall and surface.
# Checks:
#  (a) the spring matrix is symmetric and gives no force for a rigid translation or rotation of ground and liner together;
#  (b) k_n = Inf, k_s = 0 reproduces the full-slip model (same mesh) to round-off;
#  (c) k_n = Inf, k_s -> Inf and finite k_n = k_s -> Inf approach the bonded model (separate mesh, shared nodes): the
#      differences of N, M, p (over peak) decrease in proportion to 1/k, and at the stiffest spring (1e4 G/R, about
#      400 times the stiffness G/dr_wall of the first soil element) each is below 1 % of its bonded peak (the
#      observations of this model are liner N, M and wall p; no displacement is observed);
#  (d) intermediate stiffness: the peak thrust lies between the slip and bonded values and grows monotonically with
#      k_s; the peak moment is recorded only (no monotonicity is claimed for it);
#  (e) guards: a bonded mesh with interface_stiffness, and invalid stiffness, are refused.
include(joinpath(@__DIR__, "common.jl"))

g93 = Dict{String,Any}()
@testset "G93 earthquake model with a spring interface" begin
    G, nu, n = 60e6, 0.3, 0.38; Ks, Kf = 36e9, 2.2e9
    Kd = 2G * (1 + nu) / (3(1 - 2nu)); a = 1 - Kd / Ks; M = 1 / (n / Kf + (a - n) / Ks)
    soil = Biot(G=G, nu=nu, n=n, rho_s=2650.0, rho_f=1000.0, alpha=a, M=M, kD=1e-5)
    liner = Elastic(E=100 * 2G * (1 + nu), nu=0.2, rho=2500.0)
    R = 2.0
    kw(slip) = P.eq_mesh_kwargs(; R, H=4.0, tl=0.1, Nth=32, Nl=2, hmax=1.0, dr_wall=R / 25, Npml=8, slip)
    hyd = Dict(:wall => :sealed, :surface => :sealed)
    w = 2pi * 2.0
    inc = vertical_body(soil, w; kind=:SV, hydraulic=:sealed)
    function obs(md)
        x = P.fd_solve(md, w, inc); y = P.fd_observe(md, x, inc); lay = P.obs_layout(md, zeros(ComplexF64, md.dm.n))
        (; N=y[lay.N], M=y[lay.M], p=y[lay.p])
    end
    rel(a, b) = maximum(abs.(a .- b)) / maximum(abs, b)
    bonded = obs(P.fd_model(; soil, liner, meshkw=kw(false), hydraulics=hyd))
    slip = obs(P.fd_model(; soil, liner, meshkw=kw(true), hydraulics=hyd))
    # (a) spring matrix properties
    mdk = P.fd_model(; soil, liner, meshkw=kw(true), hydraulics=hyd, interface_stiffness=(1e9, 1e9))
    Kif = mdk.mesh.info[:interface_spring]
    @test norm(Kif - transpose(Kif), Inf) <= 1e-12 * norm(Kif, Inf)
    X = mdk.mesh.X
    for (name, uf) in (("tx", k -> (1.0, 0.0)), ("ty", k -> (0.0, 1.0)), ("rot", k -> (-X[2, k], X[1, k])))
        u = zeros(mdk.dm.n)
        for k in axes(X, 2), i in 1:2
            d = mdk.dm.U[i, k]; d > 0 && (u[d] = uf(k)[i])
        end
        r = norm(Kif * u) / (norm(Kif, Inf) * norm(u, Inf)); g93["rigid_$name"] = r
        @test r <= 1e-12
    end
    # (b) slip limit
    s0 = obs(P.fd_model(; soil, liner, meshkw=kw(true), hydraulics=hyd, interface_stiffness=(Inf, 0.0)))
    g93["slip_limit"] = Dict(q => rel(getfield(s0, q), getfield(slip, q)) for q in (:N, :M, :p))
    @test all(v <= 1e-9 for v in values(g93["slip_limit"]))
    # (c) bonded limit, two families
    k0 = G / R
    for (fam, kf) in (("rigid_normal", s -> (Inf, s)), ("finite", s -> (s, s)))
        d = Dict{String,Any}()
        for f in (1e2, 1e3, 1e4)
            r = obs(P.fd_model(; soil, liner, meshkw=kw(true), hydraulics=hyd, interface_stiffness=kf(f * k0)))
            d[string(f)] = Dict(String(q) => rel(getfield(r, q), getfield(bonded, q)) for q in (:N, :M, :p))
        end
        g93["bonded_limit_" * fam] = d
        for q in ("N", "M", "p")
            e = [d[string(f)][q] for f in (1e2, 1e3, 1e4)]
            @test e[3] < e[2] < e[1]                     # decreasing
            @test e[2] / e[3] > 5                       # about 1/k
            @test e[3] < 1e-2                           # final bonded-limit accuracy at k = 1e4 G/R
        end
    end
    # (d) intermediate stiffness: peak thrust between slip and bonded, monotone in k_s (thrust only)
    pk = Dict{String,Any}()
    for f in (0.1, 1.0, 10.0)
        r = obs(P.fd_model(; soil, liner, meshkw=kw(true), hydraulics=hyd, interface_stiffness=(Inf, f * k0)))
        pk[string(f)] = Dict("N" => maximum(abs, r.N), "M" => maximum(abs, r.M))
    end
    pk["slip"] = Dict("N" => maximum(abs, slip.N), "M" => maximum(abs, slip.M))
    pk["bonded"] = Dict("N" => maximum(abs, bonded.N), "M" => maximum(abs, bonded.M))
    g93["peaks_ks_over_G_R"] = pk
    Ns = [pk[k]["N"] for k in ("slip", "0.1", "1.0", "10.0", "bonded")]
    @test issorted(Ns)                                    # thrust grows from slip to bonded
    # (e) guards
    @test_throws ArgumentError P.fd_model(; soil, liner, meshkw=kw(false), hydraulics=hyd, interface_stiffness=(1e9, 1e9))
    @test_throws ArgumentError P.fd_model(; soil, liner, meshkw=kw(true), hydraulics=hyd, interface_stiffness=(1e9, -1.0))
end
save_result("g93_eq_interface_spring", g93)
