# Manufactured-solution definitions shared by G2 (unit square), G17 (tunnel mesh) and the G15 probes.
struct Trig
    A::Vector{Float64}; a::Vector{Float64}; b::Vector{Float64}; c::Vector{Float64}
end
val(t::Trig, x, y) = sum(t.A[j] * sin(t.a[j] * x + t.b[j] * y + t.c[j]) for j in eachindex(t.A))
grad(t::Trig, x, y) = (sum(t.A[j] * t.a[j] * cos(t.a[j] * x + t.b[j] * y + t.c[j]) for j in eachindex(t.A)),
                       sum(t.A[j] * t.b[j] * cos(t.a[j] * x + t.b[j] * y + t.c[j]) for j in eachindex(t.A)))
function hess(t::Trig, x, y)
    s(j) = -t.A[j] * sin(t.a[j] * x + t.b[j] * y + t.c[j])
    (sum(s(j) * t.a[j]^2 for j in eachindex(t.A)), sum(s(j) * t.a[j] * t.b[j] for j in eachindex(t.A)),
     sum(s(j) * t.b[j]^2 for j in eachindex(t.A)))
end

const UX = Trig([1.0, 0.3], [1.3, 2.9], [0.7, -1.9], [0.2, 1.0])
const UY = Trig([0.8, -0.4], [-0.9, 2.2], [1.6, 2.5], [0.5, -0.3])
const WX = Trig([0.6, 0.5], [2.1, -1.1], [-1.2, 2.7], [1.1, 0.4])
const WY = Trig([-0.7, 0.35], [1.7, 3.1], [0.8, -2.3], [0.9, 2.0])
const PP = Trig([1.0, 0.4], [1.9, -2.6], [1.4, 1.2], [0.3, 0.8])
const FIELDS = (UX, UY, WX, WY, PP)

"Nondimensional material: G = 1, nu = 0.3, n = 0.3, ms = 1.4, mf = 0.3, bD = 2, g = 1."
mms_material(; alpha, invM, tau=1.0) = Biot(G=1.0, nu=0.3, n=0.3, rho_s=2.0, rho_f=1.0, alpha=alpha, invM=invM, kD=0.09 / 2, g=1.0, tau=tau)

function exact(m::Biot, x, y; pscale=1.0, F=FIELDS)
    UX, UY, WX, WY, PP = F
    lam, G, n, a = P.lame(m), m.G, m.n, m.alpha
    U = [val(UX, x, y), val(UY, x, y)]; W = [val(WX, x, y), val(WY, x, y)]
    p = P.pressure_free(m) ? 0.0 : pscale * val(PP, x, y)
    gUx, gUy = grad(UX, x, y), grad(UY, x, y); gWx, gWy = grad(WX, x, y), grad(WY, x, y)
    divU = gUx[1] + gUy[2]; divW = gWx[1] + gWy[2]
    gp = P.pressure_free(m) ? (0.0, 0.0) : pscale .* grad(PP, x, y)
    hx, hy = hess(UX, x, y), hess(UY, x, y)
    ddivU = (hx[1] + hy[2], hx[2] + hy[3])          # grad(div U)
    lapU = (hx[1] + hx[3], hy[1] + hy[3])
    divs = [(lam + G) * ddivU[i] + G * lapU[i] for i in 1:2]
    s2 = (lam * divU + 2G * gUx[1], lam * divU + 2G * gUy[2], G * (gUx[2] + gUy[1]))
    (; U, W, p, divU, divW, gp, divs, s2, gU=[gUx[1] gUx[2]; gUy[1] gUy[2]])
end

function forcing(m::Biot, omega; pscale=1.0, F=FIELDS)
    b = P.drag(m); n = m.n; a = m.alpha
    fs(x, y) = (e = exact(m, x, y; pscale=pscale, F=F);
        -e.divs .+ (a - n) .* collect(e.gp) .- omega^2 .* (P.mss(m) .* e.U .+ P.msf(m) .* e.W) .- im * omega * b .* (e.U .- e.W))
    ff(x, y) = (e = exact(m, x, y; pscale=pscale, F=F);
        n .* collect(e.gp) .- omega^2 .* (P.msf(m) .* e.U .+ P.mff(m) .* e.W) .+ im * omega * b .* (e.U .- e.W))
    gs(x, y) = (e = exact(m, x, y; pscale=pscale, F=F);
        (P.pressure_free(m) ? 0.0 : e.p * m.invM) + (a - n) * e.divU + n * e.divW)
    fs, ff, gs
end

const DISTORT = (x, y) -> (x + 0.06 * sin(2pi * y) * sin(pi * x), y + 0.05 * sin(2pi * x) * sin(pi * y))

"Solve the MMS on an nxn mesh; returns relative L2 errors of U, W, p and H1 seminorm of U."
function mms_solve(m::Biot, nel; omega=1.5, pscale=1.0, equal_order=false)
    mesh = rect_mesh(0.0, 1.0, 0.0, 1.0, nel, nel; distort=DISTORT)
    mats = Any[m]; dm = P.build_dofs(mesh, mats)
    ps = 1.0
    fs, ff, gs = forcing(m, omega; pscale=pscale)
    A = P.assemble(mesh, dm, mats, omega; ps=ps, nq=3)
    f = zeros(ComplexF64, dm.n)
    for e in axes(mesh.E, 2)
        nodes = mesh.E[:, e]
        f[P.elemdofs(dm, nodes, m)] .+= P.biot_load(mesh.X[:, nodes], m, fs, ff, gs; ps=ps, nq=5)
    end
    # tractions on the top side y = 1 (outward normal (0,1)): solid (s'' - (a-n) p I) n, fluid -n p n
    xg, wg = P.gauss1d(5)
    top = Set(mesh.sets[:top])
    for e in axes(mesh.E, 2)
        nodes = mesh.E[:, e]
        (nodes[4] in top && nodes[3] in top) || continue
        Xe = mesh.X[:, nodes]
        for (xi, w) in zip(xg, wg)
            N, dN = P.shape_q9(xi, 1.0)
            x = sum(N .* Xe[1, :]); y = sum(N .* Xe[2, :])
            ds = hypot(sum(dN[1, :] .* Xe[1, :]), sum(dN[1, :] .* Xe[2, :])) * w
            ex = exact(m, x, y; pscale=pscale)
            ts = [ex.s2[3], ex.s2[2] - (m.alpha - m.n) * ex.p]; tf = [0.0, -m.n * ex.p]
            for k in 1:9
                f[dm.U[1, nodes[k]]] += N[k] * ts[1] * ds; f[dm.U[2, nodes[k]]] += N[k] * ts[2] * ds
                f[dm.W[1, nodes[k]]] += N[k] * tf[1] * ds; f[dm.W[2, nodes[k]]] += N[k] * tf[2] * ds
            end
        end
    end
    c = P.Constraints()
    for k in unique(vcat(mesh.sets[:left], mesh.sets[:right], mesh.sets[:bottom]))
        x, y = mesh.X[:, k]; ex = exact(m, x, y; pscale=pscale)
        P.fixnode!(c, dm, k, (U=ex.U, W=ex.W, P=0.0))
    end
    T, g = P.transformation(dm, c)
    x, nred = P.solve_constrained(A, f, T, g)
    gpr = P.pressure_free(m) ? nothing : P.recover_gradp(mesh, dm, mats, x; ps=ps)
    mms_errors(mesh, dm, m, x, ps, pscale; gprec=gpr, omega=omega, ffun=ff), nred
end

function mms_errors(mesh, dm, m, x, ps, pscale; gprec=nothing, omega=nothing, ffun=nothing)
    eU = eW = ep = eH = egp = eWr = 0.0; nU = nW = np_ = nH = ngp = 0.0
    for e in axes(mesh.E, 2)
        nodes = mesh.E[:, e]; Xe = mesh.X[:, nodes]
        ue = x[P.elemdofs(dm, nodes, m)]
        for (xi, eta, w) in P.gauss2d(5)
            fh = P.biot_point(Xe, m, ue, xi, eta; ps=ps)
            _, dN = P.shape_q9(xi, eta); detJ, _ = P.jacobian(Xe, dN)
            ex = exact(m, fh.x, fh.y; pscale=pscale)
            wt = w * detJ
            eU += sum(abs2, fh.U .- ex.U) * wt; nU += sum(abs2, ex.U) * wt
            eW += sum(abs2, fh.W .- ex.W) * wt; nW += sum(abs2, ex.W) * wt
            if gprec !== nothing   # recovered W from the fluid momentum law and the recovered grad p
                Wr = P.recovered_W(m, omega, fh.U, P.gradp_at(mesh, gprec, e, xi, eta); ff=collect(ffun(fh.x, fh.y)))
                eWr += sum(abs2, Wr .- ex.W) * wt
            end
            ep += abs2(fh.p - ex.p) * wt; np_ += abs2(ex.p) * wt
            eH += sum(abs2, fh.gU .- ex.gU) * wt; nH += sum(abs2, ex.gU) * wt
            if !P.pressure_free(m)     # gradient of the Q1 pressure
                _, dNd = P.shape_q9(xi, eta)
                g1 = [0.25 * P.REF_XI[i] * (1 + P.REF_ETA[i] * eta) for i in 1:4]
                g2_ = [0.25 * P.REF_ETA[i] * (1 + P.REF_XI[i] * xi) for i in 1:4]
                J = [sum(dNd[1, :] .* Xe[1, :]) sum(dNd[1, :] .* Xe[2, :]); sum(dNd[2, :] .* Xe[1, :]) sum(dNd[2, :] .* Xe[2, :])]
                pn = ps .* ue[37:40]
                gp = J \ [sum(g1 .* pn), sum(g2_ .* pn)]
                egp += sum(abs2, gp .- collect(ex.gp)) * wt; ngp += sum(abs2, collect(ex.gp)) * wt
            end
        end
    end
    (U=sqrt(eU / nU), W=sqrt(eW / nW), p=np_ > 0 ? sqrt(ep / np_) : sqrt(ep), H1U=sqrt(eH / nH), H1p=ngp > 0 ? sqrt(egp / ngp) : 0.0,
     Wrec=gprec === nothing ? NaN : sqrt(eWr / nW))
end

rates(e) = [log2(e[i] / e[i+1]) for i in 1:length(e)-1]

"Elastic (single-phase) exact fields for the same displacement trigs: U, div sigma, grad U."
function exact_elastic(e::Elastic, x, y; F=FIELDS)
    UX, UY = F[1], F[2]
    lam, G = P.lame(e), e.G
    U = [val(UX, x, y), val(UY, x, y)]
    gUx, gUy = grad(UX, x, y), grad(UY, x, y)
    hx, hy = hess(UX, x, y), hess(UY, x, y)
    ddivU = (hx[1] + hy[2], hx[2] + hy[3]); lapU = (hx[1] + hx[3], hy[1] + hy[3])
    divs = [(lam + G) * ddivU[i] + G * lapU[i] for i in 1:2]
    (; U, divs, gU=[gUx[1] gUx[2]; gUy[1] gUy[2]])
end

"Consistent body-force load of a single-phase element (2 nn dofs)."
function elastic_load(Xe, fs; nq=5)
    nn = size(Xe, 2); F = zeros(ComplexF64, 2nn); shp = P.autoshp(Xe)
    for (xi, eta, w) in P.gauss2d(nq)
        N, dN = P.shape(shp, xi, eta); detJ, _ = P.jacobian(Xe, dN)
        x = sum(N .* Xe[1, :]); y = sum(N .* Xe[2, :]); a = fs(x, y); wt = detJ * w
        for k in 1:nn; F[2k-1] += N[k] * a[1] * wt; F[2k] += N[k] * a[2] * wt; end
    end
    F
end
