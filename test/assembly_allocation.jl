# Self-contained checks of the opt-in planned assembly, the solve/postprocessing allocation fixes,
# the point locator and the type-stable incident fields. No historical results/ or external references.
# julia --project=PoroWave-0.3.0 PoroWave-0.3.0/test/assembly_allocation.jl
using PoroWave, LinearAlgebra, SparseArrays, Test, SHA
const P = PoroWave

bits(v) = bytes2hex(sha256(reinterpret(UInt8, vec(collect(v)))))
same_bits(A::SparseMatrixCSC, B::SparseMatrixCSC) =
    size(A) == size(B) && A.colptr == B.colptr && rowvals(A) == rowvals(B) && bits(nonzeros(A)) == bits(nonzeros(B))

meshkw(; lined=true) = (R=2.0, h=6.0, tl=lined ? 0.2 : 0.0, Nl=2, Nth=12, Ls=3.0, dr_wall=0.15, gr=1.25, gout=1.25, hmax=4.0,
                        a=8.0, d=12.0, Lx=16.0, Ly=20.0, Lpml=12.0, Npml=3)
soil() = Biot(G=1e7, nu=0.3, n=0.35, rho_s=2650.0, rho_f=1000.0, alpha=0.95, M=1e8, kD=1e-3)
liner() = Elastic(E=2.6e9, nu=0.2, rho=2500.0)
const ω = 2π * 0.7
pml_for(s) = P.design_body_pml(s, ω; x0=16.0, y0=-20.0, L=12.0, attenuation=10.0, reach=0.0, order=2)
inc_for(s) = P.vertical_body(s, ω; kind=:SV, hydraulic=:sealed, amplitude=1e-4)

"Mesh, DofMap and materials of a run_tunnel configuration (solve = false)."
function setup(; s=soil(), l=liner(), interface=:bonded, q8=false, hyd_wall=:sealed)
    P.run_tunnel(; soil=s, liner=l, omega=ω, inc=inc_for(s isa P.UWQ8 ? s.b : s), pml=pml_for(s isa P.UWQ8 ? s.b : s),
                 meshkw=meshkw(; lined=l !== nothing), interface, q8, hyd_wall, ps=1e7, nq=3, verbose=false, solve=false)
end

@testset "assembly allocation" begin
    pmlS = pml_for(soil())
    @testset "workspace element kernels are bitwise identical" begin
        r = setup()
        mats = Any[soil(), liner(), EQBiot(soil(), 8e6, 0.05),
                   Biot(G=1e7, nu=0.3, n=0.35, rho_s=2650.0, rho_f=1000.0, alpha=0.95, M=0.0, kD=1e-3),
                   Biot(G=1e7, nu=0.3, n=0.35, rho_s=2650.0, rho_f=1000.0, alpha=0.95, M=1e8, kD=1e-3, tau=1.4, inertia=:full)]
        X9 = r.mesh.X[:, r.mesh.E[:, findfirst(==(:pml), r.mesh.region)]]
        for (X, shp) in ((X9, :Q9), (X9[:, 1:8], :Q8)), nq in (2, 3, 4), m in mats, st in (nothing, pmlS)
            rt = P.ReferenceTable(shp, nq); ws = P.ElementWorkspace(size(X, 2))
            Se = P.element_matrix(X, m, ω; stretch=st, nq=nq, ps=1e7)
            nt = P.element_matrix!(ws, rt, X, m, ω, st, 1e7)
            @test nt == size(Se, 1) && bits(ws.S[1:nt, 1:nt]) == bits(Se)
        end
        rt = P.ReferenceTable(:Q9, 3); ws = P.ElementWorkspace(9)
        P.element_matrix!(ws, rt, X9, soil(), ω, pmlS, 1e7)
        @test (@allocated P.element_matrix!(ws, rt, X9, soil(), ω, pmlS, 1e7)) == 0
        @test_throws ErrorException P.element_matrix!(ws, rt, X9[:, [2, 1, 3, 4, 5, 6, 7, 8, 9]] .* [1, -1], soil(), ω, nothing, 1e7)
    end

    @testset "planned assembly is bitwise identical ($name)" for (name, kw) in (
            ("Q9 sealed bonded", (;)), ("Q9 drained wall", (; hyd_wall=:drained)), ("Q9 slip", (; interface=:slip)),
            ("Q9 pressure-free", (; s=Biot(G=1e7, nu=0.3, n=0.35, rho_s=2650.0, rho_f=1000.0, alpha=0.95, M=0.0, kD=1e-3))),
            ("Q8 equal order", (; s=P.UWQ8(soil()), q8=true)), ("unlined", (; l=nothing)))
        r = setup(; kw...)
        pml = pml_for(soil())
        plan = AssemblyPlan(r.mesh, r.dm, r.mats)
        for w in (ω, 1.9ω), (ps, nq) in ((1e7, 3), (1.0, 4))
            A0 = P.assemble(r.mesh, r.dm, r.mats, w; pml, ps, nq)
            A1 = P.assemble(r.mesh, r.dm, r.mats, w; pml, ps, nq, plan)
            @test same_bits(A0, A1)
        end
        A = P.pattern_matrix(plan)
        P.assemble!(A, plan, r.mesh, r.dm, r.mats, ω; pml, ps=1e7, nq=3)
        bytes = @allocated P.assemble!(A, plan, r.mesh, r.dm, r.mats, ω; pml, ps=1e7, nq=3)
        @test same_bits(A, P.assemble(r.mesh, r.dm, r.mats, ω; pml, ps=1e7, nq=3))
        name == "Q8 equal order" || @test bytes < 512 * size(r.mesh.E, 2)   # per-element dispatch boxing only
    end

    @testset "plan validation" begin
        r = setup(); plan = AssemblyPlan(r.mesh, r.dm, r.mats)
        other = setup(; interface=:slip)
        @test_throws ArgumentError P.assemble(other.mesh, other.dm, other.mats, ω; plan)
        pf = Biot(G=1e7, nu=0.3, n=0.35, rho_s=2650.0, rho_f=1000.0, alpha=0.95, M=0.0, kD=1e-3)
        @test_throws ArgumentError P.assemble(r.mesh, r.dm, Any[pf, liner()], ω; plan)      # different dof classes
        A = P.pattern_matrix(plan); A2 = sparse(A); A2[1, end] = 1.0im
        @test_throws ArgumentError P.assemble!(A2, plan, r.mesh, r.dm, r.mats, ω)
        @test_throws ArgumentError P.run_tunnel(; soil=soil(), omega=ω, inc=inc_for(soil()), pml=pml_for(soil()),
                                                meshkw=meshkw(), verbose=false, assembly=:fast)
    end

    @testset "run_tunnel outputs unchanged by planned assembly" begin
        base = (; soil=soil(), liner=liner(), omega=ω, inc=inc_for(soil()), pml=pml_for(soil()), meshkw=meshkw(),
                ps=1e7, verbose=false)
        r0 = P.run_tunnel(; base...)
        r1 = P.run_tunnel(; base..., assembly=:planned)
        prep = P.run_tunnel(; base..., solve=false)
        plan = AssemblyPlan(prep.mesh, prep.dm, prep.mats)
        r2 = P.run_tunnel(; base..., mesh=prep.mesh, assembly=plan)
        for r in (r1, r2)
            @test bits(r.x) == bits(r0.x)
            for q in (:ur, :ut, :p, :srr, :stt, :srt, :stt_eff)
                @test bits(getfield(r.wall, q)) == bits(getfield(r0.wall, q))
            end
            for q in (:N, :M, :V)
                @test bits(getfield(r.liner, q)) == bits(getfield(r0.liner, q))
            end
            @test r.linear_solve.backward_error == r0.linear_solve.backward_error
        end
    end

    @testset "point locator matches the linear scan" begin
        r = setup()
        L = PointLocator(r.mesh)
        PointLocator(r.mesh)
        @test (@allocated PointLocator(r.mesh)) < 2048 * size(r.mesh.E, 2)        # linear in the element count
        @test length(L.elems) == L.start[end] - 1 && issorted(L.elems[L.start[1]:L.start[2]-1])
        xs = range(-30, 30; length=41); ys = range(-34, 2; length=37)
        pts = vec([(x, y) for x in xs, y in ys])
        append!(pts, [(r.mesh.X[1, k], r.mesh.X[2, k]) for k in 1:7:size(r.mesh.X, 2)])          # nodes and shared edges
        append!(pts, [(1e3, 0.0), (0.0, -1e3), (NaN, 0.0), (0.0, Inf), (0.0, 0.0), (0.0, -6.0)])  # outside and in the cavity
        @test all(isequal(P.locate(L, p...), P.locate(r.mesh, p...)) for p in pts)
        keep = findall(==(2), r.mesh.mat)
        @test P.locate(r.mesh, r.mesh.X[1, r.mesh.E[1, keep[1]]], r.mesh.X[2, r.mesh.E[1, keep[1]]]; elements=keep) !== nothing
    end

    @testset "type-stable incident fields and wall barrier" begin
        s = soil()
        body = inc_for(s); ray = rayleigh(s, ω; hydraulic=:sealed, ux0=1e-4 + 0im)
        @test body isa P.BodyWave{Biot} && ray isa P.PlaneWave{Biot}
        @test P.BodyWave(1im, 2, body.modes, s, :none, 0) isa P.BodyWave{Biot}       # former field conversions kept
        @inferred P.field(body, 1.0, -2.0)
        @inferred P.field(ray, 1.0, -2.0)
        base = (; soil=s, liner=liner(), omega=ω, inc=body, pml=pml_for(s), meshkw=meshkw(), ps=1e7, verbose=false)
        r = P.run_tunnel(; base...)
        wall = r.mesh.sets[:wall]
        pos = Dict(k => i for (i, k) in enumerate(wall)); acc = [zeros(ComplexF64, 13) for _ in wall]; cnt = zeros(Int, length(wall))
        @inferred P.wall_accumulate!(acc, cnt, pos, r.mesh, r.dm, s, r.x, 1e7, r.mesh.info[:yc], nothing, nothing)
    end
end
