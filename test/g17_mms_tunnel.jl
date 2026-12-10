# G17 Manufactured solution on the production tunnel mesh (curved O-grid, graded, bonded liner): verifies the assembly on
# the real geometry and the soil-liner coupling. Production soil (SI), omega = 2 pi x 1 Hz, liner E = 26 GPa, t = 0.1 m;
# smooth trigonometric exact fields with length scale 40 m (the G2 fields scaled; at 15 m the 8/4/2 m far-field elements were pre-asymptotic: U 1.5-2.2, p 0.9). Dirichlet U, W (exact) on the outer
# boundary, the surface, the wall (shared soil/liner nodes) and the liner inner surface; p free (finite M). Body forces
# per material from the strong form (Biot: solid, fluid, constraint source; liner: elastic). Three meshes with every
# element size halved, including the outer strips (unrefined 5 m strip elements polluted the interior: rates 1.3 / 0.9);
# L2 errors over all elements (no PML stretching here). Expected rates: U 3,
# p 2, liner U 3, recovered W 2, W >= 1.4 (G2).
include(joinpath(@__DIR__, "common.jl"))
include(joinpath(@__DIR__, "mms_defs.jl"))

const L0 = 40.0     # length scale of the manufactured fields: >= 10 elements per wavelength on the coarsest mesh (hmax 8 m)
scaled(t::Trig) = Trig(t.A, t.a ./ L0, t.b ./ L0, t.c)
const FS = map(scaled, FIELDS)

function tunnel_mms(level; R=2.0, h=4.0)
    f2 = 2^(level - 1)
    mesh = tunnel_mesh(R=R, h=h, tl=0.1, Nl=2 * f2, Nth=32 * f2, hmax=8.0 / f2, a=20.0, d=24.0, Lx=40.0, Ly=44.0, Lpml=20.0, Npml=4 * f2,
                       dr_wall=R / (50 * f2))
    soil = production_material(); liner = Elastic(E=26e9, nu=0.2, rho=2500.0)
    mats = Any[soil, liner]; dm = P.build_dofs(mesh, mats); omega = 2pi; ps = soil.G; psc = 1e6
    fs, ff, gs = forcing(soil, omega; pscale=psc, F=FS)
    fl(x, y) = (e = exact_elastic(liner, x, y; F=FS); -e.divs .- omega^2 * liner.rho .* e.U)
    A = P.assemble(mesh, dm, mats, omega; ps=ps, nq=3)
    f = zeros(ComplexF64, dm.n)
    for e in axes(mesh.E, 2)
        nodes = mesh.E[:, e]; Xe = mesh.X[:, nodes]; m = mats[mesh.mat[e]]
        d = P.elemdofs(dm, nodes, m)
        f[d] .+= m isa Biot ? P.biot_load(Xe, m, fs, ff, gs; ps=ps, nq=5) : elastic_load(Xe, fl; nq=5)
    end
    c = P.Constraints()
    for k in unique(vcat(mesh.sets[:outer], mesh.sets[:surface], mesh.sets[:wall], mesh.sets[:liner_inner]))
        ex = exact(soil, mesh.X[1, k], mesh.X[2, k]; pscale=psc, F=FS)
        P.fixnode!(c, dm, k, (U=ex.U, W=ex.W, P=0.0))      # fix! skips absent (liner) W dofs
    end
    T, g = P.transformation(dm, c)
    x, nred = P.solve_constrained(A, f, T, g)
    gp = P.recover_gradp(mesh, dm, mats, x; ps=ps)
    eU = eW = ep = eWr = eL = 0.0; nU = nW = np_ = nL = 0.0
    for e in axes(mesh.E, 2)
        nodes = mesh.E[:, e]; Xe = mesh.X[:, nodes]; m = mats[mesh.mat[e]]
        ue = P.local_solution(dm, mesh, x, e, m)
        for (xi, eta, w) in P.gauss2d(4)
            fh = P.point_fields(Xe, m, ue, xi, eta; ps=ps)
            _, dN = P.shape(P.autoshp(Xe), xi, eta); detJ, _ = P.jacobian(Xe, dN); wt = w * detJ
            if m isa Biot
                ex = exact(soil, fh.x, fh.y; pscale=psc, F=FS)
                eU += sum(abs2, fh.U .- ex.U) * wt; nU += sum(abs2, ex.U) * wt
                eW += sum(abs2, fh.W .- ex.W) * wt; nW += sum(abs2, ex.W) * wt
                ep += abs2(fh.p - ex.p) * wt; np_ += abs2(ex.p) * wt
                Wr = P.recovered_W(m, omega, fh.U, P.gradp_at(mesh, gp, e, xi, eta); ff=collect(ff(fh.x, fh.y))); eWr += sum(abs2, Wr .- ex.W) * wt
            else
                ex = exact_elastic(liner, fh.x, fh.y; F=FS)
                eL += sum(abs2, fh.U .- ex.U) * wt; nL += sum(abs2, ex.U) * wt
            end
        end
    end
    (; U=sqrt(eU / nU), W=sqrt(eW / nW), Wrec=sqrt(eWr / nW), p=sqrt(ep / np_), Uliner=sqrt(eL / nL), dofs=nred, nel=size(mesh.E, 2))
end

g17 = Dict{String,Any}()
@testset "G17 manufactured solution on the tunnel mesh" begin
    errs = [tunnel_mms(l) for l in 1:3]
    for (l, e) in enumerate(errs)
        @printf("  level %d: %7d dofs  U %.2e  W %.2e  W_rec %.2e  p %.2e  liner U %.2e\n", l, e.dofs, e.U, e.W, e.Wrec, e.p, e.Uliner)
    end
    r = Dict(q => [log2(getfield(errs[i], q) / getfield(errs[i+1], q)) for i in 1:2] for q in (:U, :W, :Wrec, :p, :Uliner))
    @printf("  rates (1->2, 2->3): U %s  W %s  W_rec %s  p %s  liner %s\n", join([@sprintf("%.2f", v) for v in r[:U]], " "),
            join([@sprintf("%.2f", v) for v in r[:W]], " "), join([@sprintf("%.2f", v) for v in r[:Wrec]], " "),
            join([@sprintf("%.2f", v) for v in r[:p]], " "), join([@sprintf("%.2f", v) for v in r[:Uliner]], " "))
    g17["levels"] = [Dict("dofs" => e.dofs, "nel" => e.nel, "U" => e.U, "W" => e.W, "Wrec" => e.Wrec, "p" => e.p, "Uliner" => e.Uliner) for e in errs]
    g17["rates"] = Dict(string(k) => v for (k, v) in r)
    @test r[:U][end] > 2.6 && r[:Uliner][end] > 2.6
    @test r[:p][end] > 1.7 && r[:Wrec][end] > 1.7 && r[:W][end] > 1.3
    @test errs[end].U < 1e-4 && errs[end].p < 1e-3
end
save_result("g17_mms_tunnel", g17)
