# G4 PML reflection.
# (a) Full space, line load: FE (PML on four sides) against the exact 2-D elastodynamic Green's function.
# (b) Half-space line load: change of the strain and pore-pressure field in the region of interest when the
#     physical domain and the PML thickness are doubled, and when the PML profile is changed. (A 2-D line
#     load has a logarithmic near field whose constant (a rigid translation, no strain) is set by the far
#     field; strains, stresses and p are the quantities used downstream.)
# (c) Cavity under the DRM-injected Rayleigh wave: change of the wall hoop stress on doubling, normalized by
#     the induced (total - incident) wall hoop stress.
include(joinpath(@__DIR__, "common.jl"))
using SpecialFunctions

"Exact 2-D elastodynamic Green's function (e^{-i w t}) for a unit line load in direction j at the origin:
mu lap u + (lam+mu) grad div u + rho w^2 u = -e_j delta. Returns the displacement gradient dU_i/dx_l."
function green_grad(el::Elastic, w, x, y, j)
    mu = el.G; lam = P.lame(el)
    ks = w * sqrt(el.rho / mu); kp = w * sqrt(el.rho / (lam + 2mu))
    # G_ij = i/(4 mu) [H0(ks r) d_ij + (1/ks^2) d_i d_j (H0(ks r) - H0(kp r))]; differentiate by complex step-free FD
    function Gvec(x, y)
        r = hypot(x, y); h(k) = hankelh1(0, k * r)
        # second derivatives of f(r) = H0(ks r) - H0(kp r): d_i d_j f = f'' xi xj / r^2 + f'/r (d_ij - xi xj/r^2)
        f1(k) = -k * hankelh1(1, k * r)
        f2(k) = -k^2 * (hankelh1(0, k * r) - hankelh1(1, k * r) / (k * r))
        fp = f1(ks) - f1(kp); fpp = f2(ks) - f2(kp)
        X = (x, y)
        [im / (4mu) * (h(ks) * (i == j) + (fpp * X[i] * X[j] / r^2 + fp / r * ((i == j) - X[i] * X[j] / r^2)) / ks^2) for i in 1:2]
    end
    d = 1e-5 * hypot(x, y)
    gx = (Gvec(x + d, y) - Gvec(x - d, y)) / (2d); gy = (Gvec(x, y + d) - Gvec(x, y - d)) / (2d)
    [gx[1] gy[1]; gx[2] gy[2]]
end

function fullspace_run(el, w, k; L=30.0, Lp=30.0, hm=1.0, att=10.0, reach=30.0)
    n = round(Int, 2(L + Lp) / hm)
    mesh = rect_mesh(-(L + Lp), L + Lp, -(L + Lp), L + Lp, n, n)
    xc = [sum(mesh.X[1, mesh.E[1:4, e]]) / 4 for e in axes(mesh.E, 2)]; yc = [sum(mesh.X[2, mesh.E[1:4, e]]) / 4 for e in axes(mesh.E, 2)]
    mesh.region .= [(abs(xc[e]) > L || abs(yc[e]) > L) ? :pml : :interior for e in eachindex(xc)]
    mats = Any[el]; dm = P.build_dofs(mesh, mats)
    c = P.Constraints()
    for s in (:left, :right, :top, :bottom), kk in mesh.sets[s]; P.fixnode!(c, dm, kk); end
    pml = design_pml(x0=L, y0=-L, L=Lp, k=k, xref=L, attenuation=att, reach=reach)
    pml = PML(pml.x0, pml.y0, pml.Lx, pml.Ly, pml.beta, pml.m, L)
    A = P.assemble(mesh, dm, mats, w; pml=pml)
    f = zeros(ComplexF64, dm.n)
    ks = argmin([hypot(mesh.X[1, j], mesh.X[2, j]) for j in 1:size(mesh.X, 2)])
    f[dm.U[2, ks]] = 1.0
    T, g = P.transformation(dm, c)
    x, nred = P.solve_constrained(A, f, T, g)
    pts = [(r * cos(t), r * sin(t)) for r in (3.0, 6.0, 10.0, 15.0, 20.0, 25.0) for t in range(0.1, 2pi; length=13)]
    vals = P.eval_points(mesh, dm, mats, x, pts)
    err = 0.0; nrm = 0.0
    for (v, (px, py)) in zip(vals, pts)
        Ge = green_grad(el, w, px, py, 2)
        err = max(err, norm(v.gU .- Ge)); nrm = max(nrm, norm(Ge))
    end
    err / nrm, nred
end

function source_run(soil, w; L=40.0, att=10.0, reach=30.0, hyd=:sealed, k, pts, Npml=10)
    # inner lines (square, a = 16, d = 20) fixed: the mesh in the region of interest is identical for all L
    mk = (R=0.0, h=4.0, Ls=3.0, dy_surf=0.05, Nth=32, hmax=5.0, a=16.0, d=20.0, Lx=L, Ly=L + 4, Lpml=L, Npml=Npml)
    mesh = tunnel_mesh(; mk...)
    mesh.region .= [r === :pml ? :pml : :interior for r in mesh.region]     # no DRM layer here
    mats = Any[soil]; dm = P.build_dofs(mesh, mats)
    c = P.Constraints()
    for kk in mesh.sets[:outer]; P.fixnode!(c, dm, kk); end
    if soil isa Biot && !P.pressure_free(soil)
        for kk in mesh.sets[:surface]; hyd === :sealed ? P.seal!(c, kk, 0.0, 1.0) : P.fix!(c, dm.P[kk]); end
    end
    pml = design_pml(x0=L, y0=-(L + 4), L=L, k=k, xref=L, attenuation=att, reach=reach)
    A = P.assemble(mesh, dm, mats, w; pml=pml, ps=soil.G)
    f = zeros(ComplexF64, dm.n)
    ks = argmin([hypot(mesh.X[1, j], mesh.X[2, j] + 4) for j in 1:size(mesh.X, 2)])
    f[dm.U[2, ks]] = 1.0 + 0im          # vertical unit line load at (0, -4)
    T, g = P.transformation(dm, c)
    x, nred = P.solve_constrained(A, f, T, g)
    vals = P.eval_points(mesh, dm, mats, x, pts; ps=soil.G)
    (; gU=[v.gU for v in vals], U=[v.U for v in vals], p=[v.p for v in vals], nred)
end

g4 = Dict{String,Any}()
@testset "G4 PML reflection" begin
    R = 2.0
    el = Elastic(G=1e8, nu=0.3, rho=2500.0)
    @testset "full space vs exact Green's function" begin
        for LR in (100.0, 500.0)
            kt = 2pi / (LR * R); w = omega_for_k(el, kt)
            e1, n1 = fullspace_run(el, w, kt; L=30.0, Lp=30.0)
            e2, n2 = fullspace_run(el, w, kt; L=30.0, Lp=30.0, hm=0.5)
            g4["fullspace_LR$(Int(LR))"] = Dict("grad_err_h1" => e1, "grad_err_h0.5" => e2, "dofs" => [n1, n2])
            @printf("  full space lambda/R=%4d: max |grad u_FE - grad u_exact| / max|grad u_exact| (r = 3..25 m) = %.2e (h=1), %.2e (h=0.5)\n", Int(LR), e1, e2)
            @test e2 < 0.01
        end
    end
    @testset "half-space line load: domain/PML doubling" begin
        pts = [(x, y) for x in -10.0:1.0:10.0 for y in -14.0:1.0:0.0 if hypot(x, y + 4) >= 2.0]
        cases = []
        for LR in (100.0, 500.0)
            kt = 2pi / (LR * R); push!(cases, ("elastic_LR$(Int(LR))", el, omega_for_k(el, kt), kt))
        end
        pr = production_material(); kt = 2pi / (100R)
        push!(cases, ("production_sealed_LR100", pr, omega_for_k(pr, kt), kt))
        for (name, soil, w, kt) in cases
            base = source_run(soil, w; L=40.0, k=kt, pts=pts)
            dbl = source_run(soil, w; L=80.0, k=kt, pts=pts)
            prof = source_run(soil, w; L=40.0, k=kt, pts=pts, att=20.0, reach=60.0)
            nrm = maximum(norm.(dbl.gU))
            r_dbl = maximum(norm.(base.gU .- dbl.gU)) / nrm
            r_prof = maximum(norm.(base.gU .- prof.gU)) / nrm
            un = maximum(norm.(dbl.U))
            rec = Dict("strain_change_doubling" => r_dbl, "strain_change_profile" => r_prof,
                "displacement_change_doubling_incl_translation" => maximum(norm.(base.U .- dbl.U)) / un, "dofs" => [base.nred, dbl.nred])
            if soil isa Biot
                rec["p_change_doubling"] = maximum(abs.(base.p .- dbl.p)) / maximum(abs.(dbl.p))
            end
            g4["source_$name"] = rec
            @printf("  half-space source %-24s strain change: doubling %.2e profile %.2e | displacement (incl. translation) %.2e %s\n",
                name, r_dbl, r_prof, rec["displacement_change_doubling_incl_translation"],
                haskey(rec, "p_change_doubling") ? @sprintf("| p %.2e", rec["p_change_doubling"]) : "")
            @test r_dbl < 0.01 && r_prof < 0.01
            haskey(rec, "p_change_doubling") && @test rec["p_change_doubling"] < 0.01
        end
    end
    @testset "cavity induced field: domain/PML doubling" begin
        for LR in (100.0, 500.0, 2000.0)
            kt = 2pi / (LR * R); w = omega_for_k(el, kt)
            inc = rayleigh(el, w; ux0=P.tust_ux0(:drained, 0.3)[1])
            out = []
            for sc in (1.0, 2.0)
                a = 10R * sc; d = 4 + 10R * sc; Lx = 2a; Ly = d + a; Lp = 2a
                mk = (R=R, h=4.0, Nth=64, hmax=5.0, a=a, d=d, Lx=Lx, Ly=Ly, Lpml=Lp, Npml=10)
                pml = design_pml(x0=Lx, y0=-Ly, L=Lp, k=kt, xref=Lx)
                res = P.run_tunnel(soil=el, omega=w, inc=inc, meshkw=mk, pml=pml, verbose=false)
                th = res.wall.theta
                sinc = [P.polar(field(inc, R * cos(t), -4 + R * sin(t)).st, t)[2] for t in th]
                push!(out, (stt=res.wall.stt, ind=res.wall.stt .- sinc, dd=P.diametral(res.wall.ur)))
            end
            r = maximum(abs.(out[1].stt .- out[2].stt)) / maximum(abs.(out[2].ind))
            rd = maximum(abs.(out[1].dd .- out[2].dd)) / maximum(abs.(out[2].dd))
            g4["cavity_elastic_LR$(Int(LR))"] = Dict("hoop_change_over_induced" => r, "diametral_change_rel" => rd)
            @printf("  cavity elastic lambda/R=%5d: doubling changes wall hoop stress by %.2e of the induced hoop stress, Delta d by %.2e\n", Int(LR), r, rd)
            @test r < 0.01 && rd < 0.01
        end
    end
end
save_result("g4_pml", g4)
