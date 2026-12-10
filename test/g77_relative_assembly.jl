# G77 Assembly in relative-flow unknowns (`assemble_relative`, `run_tunnel(...; reduced_unknowns=:relative_assembled)`).
# (a) element matrix: equal to the congruence Q^T S Q of the default element at moderate drag (all element options);
#     digits lost by the default element when drag and stiffness share a number (none for an elastic skeleton, since
#     the drag is imaginary and the stiffness real; up to 7e-9 at kD = 1e-12 with hysteretic damping or in the
#     boundary zone);
# (b) small saturated block, exact reference in 256-bit arithmetic of the relative system: the three ways of solving
#     agree at moderate conductivity; at low conductivity the error of the absolute assembly is its rounding loss;
# (c) closed-form column with a free-draining top at kD = 1e-6, 1e-9, 1e-12 m/s, drainage layer resolved: the three
#     strategies have the same (discretisation) error;
# (d) lined tunnel: same wall fields and liner forces as the default assembly at production conductivity (body wave,
#     Rayleigh wave, leaky wall), `x_relative` returned, automatic fallback reaches the relative assembly.
include(joinpath(@__DIR__, "common.jl"))
include(joinpath(@__DIR__, "closed_form_runs.jl"))
using SHA
bits(v) = bytes2hex(sha256(reinterpret(UInt8, vec(collect(v)))))

g77 = Dict{String,Any}()
@testset "G77 assembly in relative-flow unknowns" begin
    X9 = [0.0 1.0 1.1 0.0 0.5 1.05 0.55 0.0 0.52; 0.0 0.0 1.0 0.9 0.0 0.5 0.95 0.45 0.47]
    function congruence(S, nn)
        nd = 2nn; Q = Matrix{ComplexF64}(I, size(S)...)
        for i in 1:nd; Q[nd + i, i] = 1; end                 # W = w + U
        transpose(Q) * S * Q
    end
    @testset "element matrix" begin
        base = production_material(kD=1e-2); w = 2pi * 3.0; worst = 0.0
        stretch = P.PML(0.2, -0.2, 1.0, 1.0, 0.3 + 2.0im, 2)
        mats = Any[base, production_material(kD=1e-2, tau=1.8), production_material(kD=1e-2, inertia=:up),
                   production_material(kD=1e-2, drag_model=:jkd), EQBiot(base, 6e6, 0.07),
                   Biot(G=1e7, nu=0.3, n=0.35, rho_s=2650.0, rho_f=1000.0, alpha=0.95, M=0.0, kD=1e-2),
                   Biot(G=1e7, nu=0.3, n=0.35, rho_s=2650.0, rho_f=1000.0, alpha=1.0, invM=0.0, kD=1e-2)]
        for m in mats, X in (X9, X9[:, 1:8]), nq in (3, 4), st in (nothing, stretch)
            S = P.element_matrix(X, m, w; stretch=st, nq=nq, ps=1e7)
            Sr = P.element_matrix_relative(X, m, w; stretch=st, nq=nq, ps=1e7)
            worst = max(worst, maximum(abs.(Sr .- congruence(S, size(X, 2)))) / maximum(abs.(Sr)))
        end
        @test worst < 1e-11
        e = Elastic(E=2.6e9, nu=0.2, rho=2500.0)
        @test bits(P.element_matrix_relative(X9, e, w)) == bits(P.element_matrix(X9, e, w))
        @test_throws ArgumentError P.element_matrix_relative(X9[:, 1:8], P.UWQ8(base), w)
        # Is anything lost when the default element adds the drag to the stiffness? The drag is imaginary and the stiffness
        # of an elastic skeleton is real, so the two do not share a number; they do with hysteretic damping (complex
        # moduli) and inside the boundary zone (complex stretch). Measured against the relative element, where the U-U
        # block never contains the drag.
        loss = Dict{String,Any}()
        for (label, mk, st) in (("elastic skeleton", m -> m, nothing), ("equivalent-linear, damping 7 %", m -> EQBiot(m, 6e6, 0.07), nothing),
                                ("boundary zone", m -> m, stretch))
            row = Dict{String,Float64}()
            for kD in (1e-5, 1e-8, 1e-10, 1e-12)
                m = mk(production_material(kD=kD))
                Sr = P.element_matrix_relative(X9, m, w; stretch=st, ps=1e7); Sc = congruence(P.element_matrix(X9, m, w; stretch=st, ps=1e7), 9)
                row[string(kD)] = maximum(abs.(Sc[1:18, 1:18] .- Sr[1:18, 1:18])) / maximum(abs.(Sr[1:18, 1:18]))
            end
            @printf("  U-U block recovered from the default element (%s): kD 1e-5 %.1e, 1e-8 %.1e, 1e-10 %.1e, 1e-12 %.1e\n", label,
                    row["1.0e-5"], row["1.0e-8"], row["1.0e-10"], row["1.0e-12"])
            loss[label] = row
        end
        @test all(v -> v < 1e-14, values(loss["elastic skeleton"]))            # no loss with real moduli outside the boundary zone
        g77["element"] = Dict("congruence_error" => worst, "stiffness_loss" => loss)
    end

    function block(kD)
        m = production_material(kD=kD); w = 2pi * 1.0
        mesh = P.rect_mesh(0.0, 1.0, -1.0, 0.0, 3, 3); mats = Any[m]
        dm = P.build_dofs(mesh, mats); c = P.Constraints()
        for k in 1:size(mesh.X, 2)
            mesh.X[2, k] < -1 + 1e-12 && P.fixnode!(c, dm, k)
        end
        T, g = P.transformation(dm, c)
        f = zeros(ComplexF64, dm.n)
        for k in 1:size(mesh.X, 2)
            mesh.X[2, k] > -1e-12 && (f[dm.U[2, k]] = 1e3 * (1 + mesh.X[1, k]); f[dm.U[1, k]] = 3e2im)
        end
        (; m, w, mesh, mats, dm, T, g, f, pairs=P.relative_pairs(dm))
    end
    @testset "block against the exact relative system" begin
        rows = Any[]
        for kD in (1e-2, 1e-6, 1e-9, 1e-12)
            b = block(kD); dm = b.dm
            A = P.assemble(b.mesh, dm, b.mats, b.w; ps=b.m.G); Ar = P.assemble_relative(b.mesh, dm, b.mats, b.w; ps=b.m.G)
            E = P.relative_shift(dm.n, b.pairs); T2 = dropzeros!((I - E) * b.T * P.relative_transform(b.T, b.pairs))
            # exact solutions (256 bit) of the relative system and of the absolute system as stored
            xr_exact, xa_exact = setprecision(BigFloat, 256) do
                big(M) = Complex{BigFloat}.(Matrix(M))
                yr = big(transpose(T2) * Ar * T2) \ Complex{BigFloat}.(transpose(T2) * b.f)
                ya = big(transpose(b.T) * A * b.T) \ Complex{BigFloat}.(transpose(b.T) * b.f)
                T2 * yr, b.T * ya
            end
            Uidx = vec(dm.U); Pidx = dm.P[dm.P .> 0]; Widx = [w for (w, _) in b.pairs if !iszero(b.T[w, :])]
            Uof = Dict(w => u for (w, u) in b.pairs)
            flux_abs(x) = [x[w] - x[Uof[w]] for w in Widx]
            rel(a, e) = Float64(maximum(abs.(a .- e)) / maximum(abs.(e)))
            ref = (U=xr_exact[Uidx], p=xr_exact[Pidx], q=xr_exact[Widx])
            errs(U, p, q) = (U=rel(U, ref.U), p=rel(p, ref.p), q=rel(q, ref.q))
            ea = errs(xa_exact[Uidx], xa_exact[Pidx], flux_abs(xa_exact))                  # rounding loss of the absolute assembly
            xabs, _ = P.solve_constrained(A, b.f, b.T, b.g)
            xfac, _ = P.solve_constrained(A, b.f, b.T, b.g; relative_pairs=b.pairs)
            xasm, _, xrel = P.solve_relative_assembled(Ar, b.f, b.T, b.g, b.pairs)
            e1 = errs(xabs[Uidx], xabs[Pidx], flux_abs(xabs)); e2 = errs(xfac[Uidx], xfac[Pidx], flux_abs(xfac))
            e3 = errs(xrel[Uidx], xrel[Pidx], xrel[Widx])
            @printf("  kD %.0e | assembly loss U %.1e p %.1e flow %.1e | absolute %.1e %.1e %.1e | relative fact. %.1e %.1e %.1e | relative assembly %.1e %.1e %.1e\n",
                    kD, ea.U, ea.p, ea.q, e1.U, e1.p, e1.q, e2.U, e2.p, e2.q, e3.U, e3.p, e3.q)
            push!(rows, Dict("kD" => kD, "assembly_loss" => ea, "absolute" => e1, "relative_factorisation" => e2, "relative_assembly" => e3))
            @test max(e3.U, e3.p, e3.q) < 1e-12                           # relative assembly: round-off at every conductivity
            @test maximum(abs.(xasm .- (xrel .+ E * xrel))) == 0
            kD == 1e-2 && @test max(e1.U, e1.p, e1.q, e2.U, e2.p, e2.q) < 1e-10
        end
        g77["block"] = rows
    end

    @testset "closed-form column, free-draining top" begin
        function run(kD, strategy)
            m = production_material(kD=kD); w = 2pi * 1.0; L = 20.0
            ell = 1 / imag(wave_numbers(m, w).kp2); dy = min(0.01, ell / 8)
            lines = sort(-cumsum(vcat([0.0], P.twosided_steps(L, dy, dy, 1.15, 0.5)))); lines[1] = -L; lines[end] = 0.0
            mesh = column_mesh(lines); mats = Any[m]
            dm = P.build_dofs(mesh, mats); c = P.Constraints()
            for k in 1:size(mesh.X, 2)
                P.fix!(c, dm.U[1, k]); P.fix!(c, dm.W[1, k])
            end
            for k in mesh.sets[:base]
                P.fix!(c, dm.U[2, k], 1.0 + 0im); P.fix!(c, dm.W[2, k], 1.0 + 0im)
            end
            for k in mesh.sets[:top]; P.fix!(c, dm.P[k]); end
            T, gv = P.transformation(dm, c); f0 = zeros(ComplexF64, dm.n); pairs = P.relative_pairs(dm)
            x, xr = if strategy === :relative_assembled
                xa, _, xrel = P.solve_relative_assembled(P.assemble_relative(mesh, dm, mats, w; ps=m.G), f0, T, gv, pairs)
                (xa, xrel)
            else
                (P.solve_constrained(P.assemble(mesh, dm, mats, w; ps=m.G), f0, T, gv; relative_pairs=strategy === :relative ? pairs : nothing)[1], nothing)
            end
            flow = xr === nothing ? (k -> x[dm.W[2, k]] - x[dm.U[2, k]]) : (k -> xr[dm.W[2, k]])
            ex = P.column_solution(m, w, L; top=:drained)
            eU = eq = ep = 0.0; Um = qm = pm = 0.0
            for k in 1:size(mesh.X, 2)
                e = ex(mesh.X[2, k])
                eU = max(eU, abs(x[dm.U[2, k]] - e[1])); Um = max(Um, abs(e[1]))
                eq = max(eq, abs(flow(k) - (e[2] - e[1]))); qm = max(qm, abs(e[2] - e[1]))
                dm.P[k] > 0 && (ep = max(ep, abs(x[dm.P[k]] * m.G - e[3])); pm = max(pm, abs(e[3])))
            end
            (; U=eU / Um, flow=eq / qm, p=ep / pm, nel=size(mesh.E, 2), ell)
        end
        rows = Any[]
        for kD in (1e-6, 1e-9, 1e-12)
            ra = run(kD, :absolute); rf = run(kD, :relative); rr = run(kD, :relative_assembled)
            @printf("  kD %.0e (layer %.1e m, %d el): absolute U %.1e p %.1e flow %.1e | relative fact. %.1e %.1e %.1e | relative assembly %.1e %.1e %.1e\n",
                    kD, rr.ell, rr.nel, ra.U, ra.p, ra.flow, rf.U, rf.p, rf.flow, rr.U, rr.p, rr.flow)
            push!(rows, Dict("kD" => kD, "absolute" => ra, "relative_factorisation" => rf, "relative_assembly" => rr))
            # U and p as in G11/G16 (1 % of the peak). The nodal relative flow is limited by the discretisation (it follows
            # the gradient of the bilinear pressure, see G2 and G16), the same in every strategy; it is bounded at 5 %.
            @test rr.U < 1e-2 && rr.p < 1e-2 && rr.flow < 5e-2
            @test abs(rr.flow - ra.flow) < 5e-3 && abs(rr.p - ra.p) < 1e-6 && abs(rr.U - ra.U) < 1e-6
        end
        g77["column"] = rows
    end

    @testset "lined tunnel" begin
        soil = production_material(); liner = Elastic(E=2.6e9, nu=0.2, rho=2500.0); w = 2pi * 0.7
        meshkw = (R=2.0, h=6.0, tl=0.2, Nl=2, Nth=16, Ls=3.0, dr_wall=0.05, gr=1.25, gout=1.25, hmax=3.0, a=8.0, d=12.0, Lx=16.0, Ly=20.0, Lpml=12.0, Npml=8)
        pml = P.design_body_pml(soil, w; x0=16.0, y0=-20.0, L=12.0, attenuation=10.0, reach=0.0, order=2)
        ray = rayleigh(soil, w; ux0=1e-3 + 0im, hydraulic=:sealed)
        cases = (("SV sealed wall", (; inc=P.vertical_body(soil, w; kind=:SV, hydraulic=:sealed, amplitude=1e-4), pml)),
                 ("P draining wall", (; inc=P.vertical_body(soil, w; kind=:fastP, hydraulic=:sealed, amplitude=1e-4), pml, hyd_wall=:drained)),
                 ("SV leaky wall", (; inc=P.vertical_body(soil, w; kind=:SV, hydraulic=:sealed, amplitude=1e-4), pml, hyd_wall=:leaky, wall_leakance=1e-6)),
                 ("SV full slip", (; inc=P.vertical_body(soil, w; kind=:SV, hydraulic=:sealed, amplitude=1e-4), pml, interface=:slip)),
                 ("Rayleigh sealed wall", (; inc=ray, pml=design_pml(x0=16.0, y0=-20.0, L=12.0, k=real(ray.k), xref=16.0))))
        for (name, kw) in cases
            common = (; soil, liner, omega=w, meshkw, ps=soil.G, verbose=false, kw...)
            ra = P.run_tunnel(; common...); rr = P.run_tunnel(; common..., reduced_unknowns=:relative_assembled)
            ch(f) = (dmax = maximum(abs.(f(rr) .- f(ra))); ref = maximum(abs.(f(ra))); ref == 0 ? dmax : dmax / ref)   # p = 0 on a free-draining wall
            d = (stt=ch(r -> r.wall.stt), p=ch(r -> r.wall.p), ur=ch(r -> r.wall.ur), N=ch(r -> r.liner.N), M=ch(r -> r.liner.M))
            @printf("  %-22s change stt %.1e p %.1e ur %.1e N %.1e M %.1e\n", name, d.stt, d.p, d.ur, d.N, d.M)
            @test max(d.stt, d.p, d.ur, d.N, d.M) < 1e-7
            @test ra.x_relative === nothing && length(rr.x_relative) == length(rr.x)
            g77[name] = Dict(pairs(d))
        end
        # automatic fallback reaches the relative assembly when the limit asks for it
        clay = production_material(kD=1e-11)
        common = (; soil=clay, liner, omega=w, inc=P.vertical_body(clay, w; kind=:SV, hydraulic=:sealed, amplitude=1e-4),
                  pml=P.design_body_pml(clay, w; x0=16.0, y0=-20.0, L=12.0, attenuation=10.0, reach=0.0, order=2), meshkw, ps=clay.G, verbose=false)
        est(mode) = P.run_tunnel(; common..., reduced_unknowns=mode, max_forward_error=Inf).linear_solve
        ea = est(:absolute); ef = est(:relative); es = est(:relative_assembled)
        @printf("  clay kD 1e-11, estimated bounds (max over groups): absolute %.1e, relative factorisation %.1e, relative assembly %.1e\n",
                ea.forward_error_max, ef.forward_error_max, es.forward_error_max)
        g77["clay_bounds"] = Dict("absolute" => ea.forward_error, "relative_factorisation" => ef.forward_error, "relative_assembly" => es.forward_error)
        @test es.forward_error_max <= ef.forward_error_max
        if es.forward_error_max < ef.forward_error_max / 3
            r = P.run_tunnel(; common..., max_forward_error=sqrt(es.forward_error_max * ef.forward_error_max))
            @test startswith(r.linear_solve.solve_strategy, "relative_assembled (automatic") && r.x_relative !== nothing
        end
        @test_throws ArgumentError P.run_tunnel(; common..., reduced_unknowns=:relative_assembled, assembly=:planned)
    end
end
save_result("g77_relative_assembly", g77)
