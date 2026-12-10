# G1 Element: comparison with the compiled production UEL (frozen_uw.f, UWBASE), symmetry,
# positivity / rigid modes, quadrature consistency, dynamic patch tests (constant strain, constant p).
include(joinpath(@__DIR__, "common.jl"))

function fortran_matrices(X, props)
    exe = uwbase_driver()
    inp = join(string.(vec(X)), " ") * "\n" * join(string.(props), " ") * "\n"
    vals = parse.(Float64, split(read(pipeline(`$exe`, stdin=IOBuffer(inp)), String)))
    K = permutedims(reshape(vals[1:1024], 32, 32)); C = permutedims(reshape(vals[1025:2048], 32, 32))
    M = permutedims(reshape(vals[2049:3072], 32, 32))
    K, C, M
end

function julia_equal_order(X, m)
    pp = P.biot_parts(X, P.lame(m), m.G, m.alpha, m.n; nq=3, shp=:Q8)
    Q = 1 / m.invM
    K = real([pp.Kd+Q*pp.KvUU Q*pp.KvUW; Q*transpose(pp.KvUW) Q*pp.KvWW])
    Mb = real(P.blockmass(pp.Mn))
    M = [P.ms(m)*Mb 0Mb; 0Mb P.mf(m)*Mb]
    C = P.drag(m) * [Mb -Mb; -Mb Mb]
    K, C, M
end

"Dynamic patch test on a distorted 3x3 Q9 patch: linear U, W and constant p (consistent with M),
body forces balancing inertia/drag of the linear field, Dirichlet U, W on the boundary."
function patch_test(m::Biot; omega=3.0, ps=m.G, nq=3)
    distort(x, y) = (x + 0.08sin(2.1x + 1.3y) * x * (1 - x) * 4, y + 0.07cos(1.7x - 0.9y) * y * (1 - y) * 4)
    mesh = rect_mesh(0.0, 1.0, 0.0, 1.0, 3, 3; distort=distort)
    U(x, y) = [1e-3 + 2e-3x - 1e-3y, -5e-4 + 1e-3x + 3e-3y]
    W(x, y) = [2e-3 - 1e-3x + 4e-3y, 1e-3 + 2e-3x - 2e-3y]
    divU = 2e-3 + 3e-3; divW = -1e-3 - 2e-3
    pex = P.pressure_free(m) ? 0.0 : (m.invM == 0 ? 1234.5 : -(1 / m.invM) * ((m.alpha - m.n) * divU + m.n * divW))
    gsrc = P.pressure_free(m) ? 0.0 : pex * m.invM + (m.alpha - m.n) * divU + m.n * divW
    b = P.drag(m)
    # strong form with linear fields: -w^2 ms U - i w b (U-W) = fs ; -w^2 mf W + i w b (U-W) = ff (grad p = 0)
    fs(x, y) = -omega^2 * P.ms(m) .* U(x, y) .- im * omega * b .* (U(x, y) .- W(x, y))
    ff(x, y) = -omega^2 * P.mf(m) .* W(x, y) .+ im * omega * b .* (U(x, y) .- W(x, y))
    mats = Any[m]; dm = P.build_dofs(mesh, mats)
    A = P.assemble(mesh, dm, mats, omega; ps=ps, nq=nq)
    f = zeros(ComplexF64, dm.n)
    for e in axes(mesh.E, 2)
        nodes = mesh.E[:, e]
        Fe = P.biot_load(mesh.X[:, nodes], m, fs, ff, (x, y) -> gsrc; ps=ps, nq=nq)
        f[P.elemdofs(dm, nodes, m)] .+= Fe
    end
    c = P.Constraints()
    bnd = unique(vcat(mesh.sets[:left], mesh.sets[:right], mesh.sets[:top], mesh.sets[:bottom]))
    for k in bnd
        x, y = mesh.X[:, k]
        P.fixnode!(c, dm, k, (U=U(x, y), W=W(x, y), P=0.0))
    end
    if m.invM == 0     # pure Dirichlet + incompressible: p defined up to a constant -> fix one node
        k = mesh.E[1, 1]; P.fix!(c, dm.P[k], pex / ps)
    end
    T, g = P.transformation(dm, c)
    x, _ = P.solve_constrained(A, f, T, g)
    eu = 0.0; ep = 0.0
    for k in 1:size(mesh.X, 2)
        xx, yy = mesh.X[:, k]
        eu = max(eu, abs(x[dm.U[1, k]] - U(xx, yy)[1]), abs(x[dm.U[2, k]] - U(xx, yy)[2]),
                 abs(x[dm.W[1, k]] - W(xx, yy)[1]), abs(x[dm.W[2, k]] - W(xx, yy)[2]))
        dm.P[k] > 0 && (ep = max(ep, abs(x[dm.P[k]] * ps - pex)))
    end
    (u_rel=eu / 5e-3, p_rel=pex == 0 ? ep : ep / abs(pex))
end

g1 = Dict{String,Any}()
@testset "G1 element" begin
    prod = production_material()
    alt = Biot(G=1e7, nu=0.3, n=0.35, rho_s=2650.0, rho_f=1000.0, alpha=0.9, M=2e8, kD=1e-5)
    Xq8 = [0.0 1.1 1.3 -0.1 0.55 1.25 0.6 -0.05; 0.0 0.1 1.2 0.9 0.02 0.65 1.1 0.45]
    @testset "equal-order pieces vs compiled UWBASE (frozen_uw.f)" begin
        for (name, m) in (("production", prod), ("alpha0.9_Q2e8", alt))
            props = [m.rho_s, m.rho_f, m.n, m.G, m.nu, m.kD, m.alpha, 1 / m.invM, 1.0, 0.0]
            Kf, Cf, Mf = fortran_matrices(Xq8, props)
            Kj, Cj, Mj = julia_equal_order(Xq8, m)
            d = Dict("K" => norm(Kf - Kj) / norm(Kf), "C" => norm(Cf - Cj) / norm(Cf), "M" => norm(Mf - Mj) / norm(Mf))
            g1["fortran_$name"] = d
            @printf("  UWBASE vs Julia (%s): K %.2e  C %.2e  M %.2e\n", name, d["K"], d["C"], d["M"])
            @test all(v < 1e-12 for v in values(d))
        end
    end
    Xq9 = [0.0 1.1 1.3 -0.1 0.55 1.25 0.6 -0.05 0.6; 0.0 0.1 1.2 0.9 0.02 0.65 1.1 0.45 0.55]
    @testset "symmetry (with and without PML stretch)" begin
        pml = PML(0.5, -10.0, 1.0, 1.0, complex(3.0, 7.0), 2)
        for st in (nothing, pml)
            S = P.biot_matrix(Xq9, prod, 2pi; stretch=st, ps=prod.G)
            a = norm(S - transpose(S)) / norm(S)
            g1[st === nothing ? "symmetry" : "symmetry_pml"] = a
            @test a < 1e-14
        end
    end
    @testset "static positivity and rigid modes" begin
        pp = P.biot_parts(Xq9, P.lame(prod), prod.G, prod.alpha, prod.n)
        Kd = real(pp.Kd)
        ev = eigvals(Symmetric(Kd))
        nzero = count(abs.(ev) .< 1e-10 * maximum(ev))
        g1["Kd_zero_modes"] = nzero; g1["Kd_min_eig_rel"] = minimum(ev) / maximum(ev)
        @test nzero == 3 && minimum(ev) > -1e-10 * maximum(ev)
        S0 = P.biot_matrix(Xq9, prod, 0.0; ps=prod.G)     # static mixed matrix
        A = S0[1:36, 1:36]; Bt = S0[1:36, 37:40]; Cpp = S0[37:40, 37:40]
        Kc = real(A - Bt * (Cpp \ transpose(Bt)))         # condensed static U-W stiffness
        evc = eigvals(Symmetric((Kc + Kc') / 2))
        g1["condensed_min_eig_rel"] = minimum(evc) / maximum(evc)
        @test minimum(evc) > -1e-10 * maximum(evc)
        x, y = Xq9[1, :], Xq9[2, :]
        rig = [vcat(repeat([1.0, 0], 9), repeat([1.0, 0], 9)), vcat(repeat([0, 1.0], 9), repeat([0, 1.0], 9)),
               vcat(vec([-y x]'), vec([-y x]'))]
        rr = maximum(norm(Kc * r) / (norm(Kc) * norm(r)) for r in rig)
        g1["rigid_mode_residual"] = rr
        @test rr < 1e-13
    end
    @testset "quadrature consistency" begin
        Xaff = [0.0 2.0 2.6 0.6 1.0 2.3 1.6 0.3 1.3; 0.0 0.4 1.9 1.5 0.2 1.15 1.7 0.75 0.95]   # parallelogram
        d_aff = norm(P.biot_matrix(Xaff, prod, 2pi; nq=3, ps=prod.G) - P.biot_matrix(Xaff, prod, 2pi; nq=5, ps=prod.G)) /
                norm(P.biot_matrix(Xaff, prod, 2pi; nq=5, ps=prod.G))
        d_cur = norm(P.biot_matrix(Xq9, prod, 2pi; nq=3, ps=prod.G) - P.biot_matrix(Xq9, prod, 2pi; nq=6, ps=prod.G)) /
                norm(P.biot_matrix(Xq9, prod, 2pi; nq=6, ps=prod.G))
        g1["quadrature_affine_3_vs_5"] = d_aff; g1["quadrature_curved_3_vs_6"] = d_cur
        @printf("  quadrature: affine 3x3 vs 5x5 %.2e ; distorted 3x3 vs 6x6 %.2e\n", d_aff, d_cur)
        @test d_aff < 1e-13
    end
    @testset "dynamic patch tests (linear U, W; constant p)" begin
        ideal = Biot(G=1e7, nu=0.3, n=0.35, rho_s=2650.0, rho_f=1000.0, alpha=1.0, invM=0.0, kD=1e-5)
        pfree = Biot(G=1e7, nu=0.3, n=0.35, rho_s=2650.0, rho_f=1000.0, alpha=1.0, M=0.0, kD=1e-5)
        for (name, m) in (("production", prod), ("ideal_undrained", ideal), ("pressure_free", pfree))
            for nq in (3, 4)   # load and matrix use the same rule (consistency of the patch test)
                r = patch_test(m; nq=nq)
                g1["patch_$(name)_nq$nq"] = Dict("u_rel" => r.u_rel, "p_rel" => r.p_rel)
                @printf("  patch %-16s nq=%d  max|u-u_ex|/|u| %.2e   max|p-p_ex|/|p| %.2e\n", name, nq, r.u_rel, r.p_rel)
                @test r.u_rel < 1e-9 && r.p_rel < 1e-8
            end
        end
    end
end
save_result("g1_element", g1)
