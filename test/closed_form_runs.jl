# Shared runners against the closed-form harmonic Biot solutions of src/analytic_biot.jl (used by G11 and G16):
# 1-D column (drained/sealed top, moving impermeable base, lateral rollers) and the radial drained cavity / draining
# liner in an annulus. Errors relative to the peak of each field; p sampled at the nodes (mixed) or at the 2x2 / 3x3
# Gauss points (equal-order UWQ8).
"One-element-wide Q9 column with the given (ascending) element y-lines."
function column_mesh(ylines; w=0.5)
    nb = P.NodeBuilder()
    XH = [0.0, w / 2, w]; YH = P.halfpoints(ylines)
    G = [P.addnode!(nb, XH[i], YH[j]) for i in eachindex(XH), j in eachindex(YH)]
    elems = [P.q9_from_grid(G, 1, j) for j in 1:length(ylines)-1]
    X, E, _ = P.compact_nodes(nb, elems)
    sets = Dict(:top => [k for k in 1:size(X, 2) if X[2, k] == ylines[end]], :base => [k for k in 1:size(X, 2) if X[2, k] == ylines[1]])
    P.Mesh(X, E, ones(Int, size(E, 2)), fill(:interior, size(E, 2)), sets, Dict{Symbol,Any}())
end

function column_run(m::Biot, omega, L; top=:drained, dy_top=0.01, g=1.15, hmax=0.5, eq=false)
    # graded at both ends: the drained top and the impermeable base (W = U imposed) both carry drainage layers
    lines = sort(-cumsum(vcat([0.0], P.twosided_steps(L, dy_top, dy_top, g, hmax))))
    lines[1] = -L; lines[end] = 0.0
    mesh = column_mesh(lines)
    eq && (mesh = q8mesh(mesh))
    mats = Any[eq ? UWQ8(m) : m]
    dm = P.build_dofs(mesh, mats); c = P.Constraints()
    for k in 1:size(mesh.X, 2)
        P.fix!(c, dm.U[1, k]); P.fix!(c, dm.W[1, k])
    end
    for k in mesh.sets[:base]
        P.fix!(c, dm.U[2, k], 1.0 + 0im); P.fix!(c, dm.W[2, k], 1.0 + 0im)
    end
    for k in mesh.sets[:top]
        # sealed: W_y = U_y (explicit MPC; seal! skips nodes whose W_x is fixed by the lateral roller)
        top === :drained ? P.fix!(c, dm.P[k]) : P.mpc!(c, dm.W[2, k], [(dm.U[2, k], 1.0)])
    end
    A = P.assemble(mesh, dm, mats, omega; ps=m.G)
    T, gv = P.transformation(dm, c)
    x, nred = P.solve_constrained(A, zeros(ComplexF64, dm.n), T, gv)
    ex = P.column_solution(m, omega, L; top=top)
    # errors: nodal U, W; p at the nodes (mixed: Q1 corner values) or at the 2x2 / 3x3 points (equal order)
    eU = 0.0; eW = 0.0; Um = 0.0; WUm = 0.0; eWU = 0.0
    for k in 1:size(mesh.X, 2)
        y = mesh.X[2, k]; e = ex(y)
        u = x[dm.U[2, k]]; wv = x[dm.W[2, k]]
        eU = max(eU, abs(u - e[1])); Um = max(Um, abs(e[1]))
        eWU = max(eWU, abs((wv - u) - (e[2] - e[1]))); WUm = max(WUm, abs(e[2] - e[1]))
    end
    pm = maximum(abs(ex(y)[3]) for y in range(-L, 0; length=4001))
    perr = Dict{String,Float64}()
    for (name, pts) in (eq ? (("2x2", P.gauss2d(2)), ("3x3", P.gauss2d(3))) : (("nodes", [(xi, eta, 1.0) for xi in (-1.0, 1.0) for eta in (-1.0, 1.0)]),))
        ep = 0.0
        for e in axes(mesh.E, 2)
            Xe = mesh.X[:, mesh.E[:, e]]; ue = P.local_solution(dm, mesh, x, e, mats[1])
            for (xi, eta, _) in pts
                f = P.point_fields(Xe, mats[1], ue, xi, eta; ps=m.G)
                ep = max(ep, abs(f.p - ex(f.y)[3]))
            end
        end
        perr[name] = ep / pm
    end
    (; U=eU / Um, WmU=eWU / WUm, p=perr, nel=size(mesh.E, 2), nred, p_peak=pm)
end

function radial_drained_run(m::Biot, omega; R=2.0, Ro=8.0, Nth=16, dr=0.01, g=1.15, hcap=0.4, liner=nothing, t=0.1, Nl=2, eq=false)
    ex0 = P.radial_drained_solution(m, omega, R, Ro; uo=1e-5 + 0im, wo=1.2e-5 + 0im, liner=liner, t=t)
    # graded at the wall and at Ro (prescribed W - U excites a slow wave there)
    rs = R .+ cumsum(P.twosided_steps(Ro - R, dr, dr, g, hcap))
    rl = liner === nothing ? Float64[] : collect(range(R - t, R; length=Nl + 1))[1:end-1]
    radii = vcat(rl, [R], rs)
    mid = vcat(fill(2, length(rl)), fill(1, length(rs)))
    mesh = polar_mesh(radii=radii, Nth=Nth, mats=mid)
    eq && (mesh = q8mesh(mesh))
    mats = eq ? Any[UWQ8(m), liner === nothing ? nothing : ElasticQ8R(liner)] : Any[m, liner]
    dm = P.build_dofs(mesh, mats); c = P.Constraints()
    so = ex0.soil(Ro)
    for k in mesh.sets[:outer]
        th = atan(mesh.X[2, k], mesh.X[1, k])
        P.fixnode!(c, dm, k, (U=[so[1] * cos(th), so[1] * sin(th)], W=[so[2] * cos(th), so[2] * sin(th)], P=0.0))
    end
    iface = mesh.sets[Symbol("ring_$(length(rl) + 1)")]
    for k in iface
        P.fix!(c, dm.P[k])                 # drained wall / draining liner (mixed); equal order: natural (nothing to fix)
    end
    A = P.assemble(mesh, dm, mats, omega; ps=m.G)
    T, gv = P.transformation(dm, c)
    x, nred = P.solve_constrained(A, zeros(ComplexF64, dm.n), T, gv)
    pts = eq ? P.gauss2d(2) : [(xi, eta, 1.0) for xi in (-1.0, 1.0) for eta in (-1.0, 1.0)]
    ep = 0.0; eu = 0.0; ewu = 0.0; pm = 0.0; um = 0.0; wum = 0.0
    for e in axes(mesh.E, 2)
        mesh.mat[e] == 1 || continue
        Xe = mesh.X[:, mesh.E[:, e]]; ue = P.local_solution(dm, mesh, x, e, mats[1])
        for (xi, eta, _) in pts
            f = P.point_fields(Xe, mats[1], ue, xi, eta; ps=m.G)
            r = hypot(f.x, f.y); s = ex0.soil(r); cth, sth = f.x / r, f.y / r
            ep = max(ep, abs(f.p - s[3])); pm = max(pm, abs(s[3]))
            ur = f.U[1] * cth + f.U[2] * sth; wr = f.W[1] * cth + f.W[2] * sth
            eu = max(eu, abs(ur - s[1])); um = max(um, abs(s[1]))
            ewu = max(ewu, abs((wr - ur) - (s[2] - s[1]))); wum = max(wum, abs(s[2] - s[1]))
        end
    end
    rec = Dict{String,Any}("p" => ep / pm, "u_r" => eu / um, "WmU" => ewu / wum, "dofs" => nred, "cond" => ex0.cond)
    if liner !== nothing
        rr = P.ring_resultants(mesh, dm, mats, x; mat=2, center=(0.0, 0.0))
        xg, wg = P.gauss1d(16); ri = R - t; rm = R - t / 2
        Nex = sum(wg[i] * t / 2 * ex0.liner(rm + t / 2 * xg[i])[3] for i in eachindex(xg))
        rec["N"] = abs(sum(rr.N) / length(rr.N) - Nex) / abs(Nex)
    end
    rec
end
