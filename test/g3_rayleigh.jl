# G3 Biot Rayleigh wave: dispersion/eigenvectors vs biot_rayleigh.py (and a BigFloat referee), limits vs
# the TUST incident formulas, and 2-D free-field runs without cavity (DRM + PML): the scattered field outside
# the DRM boundary must vanish and the interior must reproduce the incident field.
include(joinpath(@__DIR__, "common.jl"))
include(joinpath(ROOT, "src", "tust_reference.jl"))

const PYREF = joinpath(RESULTS, "python_rayleigh_ref.json")
const PYCACHE = joinpath(ROOT, "results", "python_rayleigh_ref.json")   # committed output of scripts/python_rayleigh_ref.py
if !isfile(PYREF)
    if isfile(PYCACHE)
        cp(PYCACHE, PYREF)
    elseif isfile(REFERENCE_PYTHON)
        run(`$REFERENCE_PYTHON -I $(joinpath(ROOT, "scripts", "python_rayleigh_ref.py")) $PYREF`)
    else
        error("G3 needs results/python_rayleigh_ref.json or POROWAVE_PYTHON with the biot_rayleigh reference module")
    end
end

"256-bit referee root of the sealed Biot Rayleigh secular equation (independent 2x2 eigen formulation)."
function bigfloat_root(m::Biot, w0, kstart)
    setprecision(256) do
        T = BigFloat
        G = T(m.G); nu = T(m.nu); n = T(m.n); al = T(m.alpha); Q = 1 / T(m.invM)
        w = T(w0); lam = 2G * nu / (1 - 2nu); b = n^2 * T(m.rho_f) * T(m.g) / T(m.kD); Ms = (1 - n) * T(m.rho_s); Mf = n * T(m.rho_f)
        A = Complex{T}[w^2*Ms+im*w*b -im*w*b; -im*w*b w^2*Mf+im*w*b]
        K = Complex{T}[lam+2G+(al-n)^2*Q n*(al-n)*Q; n*(al-n)*Q n^2*Q]
        c2 = det(K); c1 = -(K[1, 1] * A[2, 2] + K[2, 2] * A[1, 1] - K[1, 2] * A[2, 1] - K[2, 1] * A[1, 2]); c0 = det(A)
        s = sqrt(c1^2 - 4c2 * c0); kaps = sort([(-c1 - s) / (2c2), (-c1 + s) / (2c2)], by=abs)
        dec(z) = (q = sqrt(z); real(q) < 0 ? -q : q)
        function smat(k)
            cols = []
            for kap in kaps
                r = -(kap * K[2, 1] - A[2, 1]) / (kap * K[2, 2] - A[2, 2])
                q = dec(k^2 - kap); U = [im * k, q]; Pf = -Q * kap * ((al - n) + n * r)
                push!(cols, [lam * (-kap) + 2G * q * U[2] + al * Pf, G * (q * U[1] + im * k * U[2]), (r - 1) * U[2] * G])
            end
            rsx = im * w * b / (w^2 * Mf + im * w * b); ks2 = (w^2 * Ms + im * w * b * (1 - rsx)) / G; qs = dec(k^2 - ks2); U = [-qs, im * k]
            push!(cols, [2G * qs * U[2], G * (qs * U[1] + im * k * U[2]), (rsx - 1) * U[2] * G])
            M = reduce(hcat, cols); M ./ [norm(M[:, j]) for j in 1:3]'
        end
        k = Complex{T}(kstart)
        for _ in 1:40
            h = T(1e-40) * abs(k)
            k -= det(smat(k)) / ((det(smat(k + h)) - det(smat(k - h))) / (2h))
        end
        ComplexF64(k)
    end
end

"TUST complex amplitude of an incident quantity at x = 0: Qhat = Q(phase 0) - i Q(phase pi/2)."
function tust_incident_complex(mode, nu, kR, yR)
    # hd irrelevant for incident(); coordinates / r_o, R = 1
    f0 = tust_incident(mode, nu, 1.0, kR, 0.0, yR, 0.0); f1 = tust_incident(mode, nu, 1.0, kR, 0.0, yR, pi / 2)
    Dict(s => getfield(f0, s) - im * getfield(f1, s) for s in (:sxx, :syy, :sxy, :ux, :uy, :p))
end

"Compare a PlaneWave against TUST incident formulas at depths y/R (units A = 1, stresses / (A k G))."
function compare_tust_profile(inc, mode, nu, R; depths=[0.0, -0.5, -2.0, -5.0, -20.0])
    k = real(inc.k); err = 0.0; sc = 0.0
    for yR in depths
        t = tust_incident_complex(mode, nu, k * R, yR)
        f = field(inc, 0.0, yR * R)
        fe = Dict(:sxx => f.st[1] / (k * inc.G), :syy => f.st[2] / (k * inc.G), :sxy => f.st[3] / (k * inc.G),
                  :ux => f.U[1], :uy => f.U[2], :p => f.p / (k * inc.G))
        for s in keys(t)
            err = max(err, abs(fe[s] - t[s])); sc = max(sc, abs(t[s]))
        end
    end
    err / sc
end

function freefield(soil, w, inc; hyd=:sealed, LR, R=2.0, hmax=5.0, dys=0.03)
    k = real(inc.k)
    mk = (R=0.0, h=4.0, Ls=3.0, dy_surf=dys, Nth=32, hmax=hmax, a=20.0, d=24.0, Lx=40.0, Ly=44.0, Lpml=40.0, Npml=10)
    pml = design_pml(x0=40.0, y0=-44.0, L=40.0, k=k, xref=40.0)
    res = P.run_tunnel(soil=soil, omega=w, inc=inc, meshkw=mk, pml=pml, hyd_surface=hyd, verbose=false)
    e = P.freefield_errors(res, inc)
    (; e..., ndof=res.ndof, kR=k * R)
end

g3 = Dict{String,Any}()
@testset "G3 Biot Rayleigh wave" begin
    @testset "dispersion and eigenvectors vs biot_rayleigh.py" begin
        ref = JSON3.read(read(PYREF, String))
        c(v) = complex(v[1], v[2])
        for cs in ref
            p = cs.material
            m = Biot(G=p.G, nu=p.nu, n=p.n, rho_s=p.rho_s, rho_f=p.rho_f, alpha=p.alpha, M=p.Q, kD=p.k_Darcy, g=p.g)
            rw = rayleigh(m, 2pi; hydraulic=Symbol(cs.hydraulic))
            dk = abs(rw.k - c(cs.k)) / abs(c(cs.k))
            ef = 0.0; sc = 0.0
            for pt in cs.points
                f = field(rw, pt.x, pt.y)
                for i in 1:2
                    ef = max(ef, abs(f.U[i] - c(pt.U[i])), abs(f.W[i] - c(pt.W[i]))); sc = max(sc, abs(f.U[i]))
                end
            end
            key = "$(cs.name)_$(cs.hydraulic)"
            rec = Dict("k_julia" => rw.k, "k_python" => c(cs.k), "dk_rel" => dk, "field_rel" => ef / sc, "secular_residual_julia" => rw.residual)
            if cs.name == "production_k1e-9"
                kb = bigfloat_root(m, 2pi, rw.k)
                rec["k_bigfloat"] = kb; rec["dk_julia_vs_bigfloat"] = abs(rw.k - kb) / abs(kb)
                rec["dk_python_vs_bigfloat"] = abs(c(cs.k) - kb) / abs(kb)
                cs.hydraulic == "sealed" && @test rec["dk_julia_vs_bigfloat"] < 1e-8
            else
                # Python stops at |det| < 1e-11 (normalized); agreement to 1e-9 in k is the meaningful level
                @test dk < 1e-9 && ef / sc < 1e-8
            end
            g3["python_$key"] = rec
            @printf("  %-22s %-8s k = %.12f%+.3ei  dk/k = %.1e  field %.1e\n", cs.name, cs.hydraulic, real(rw.k), imag(rw.k), dk, ef / sc)
        end
    end
    @testset "limits vs TUST incident formulas" begin
        R = 2.0; LR = 500.0; kt = 2pi / (LR * R)
        el = Elastic(G=1e8, nu=0.3, rho=2500.0)
        w = omega_for_k(el, kt); ux0, q = P.tust_ux0(:drained, 0.3)
        inc = rayleigh(el, w; ux0=ux0)
        qel = w / real(inc.k) / sqrt(el.G / el.rho)
        e1 = compare_tust_profile(inc, :drained, 0.3, R)
        # pressure-free Biot (M = 0), small kD: elastic with total density
        pf = Biot(G=1e8, nu=0.3, n=0.35, rho_s=(2500 - 350) / 0.65, rho_f=1000.0, alpha=1.0, M=0.0, kD=1e-9)
        wp = omega_for_k(pf, kt); incp = rayleigh(pf, wp; ux0=ux0, hydraulic=:drained)
        e2 = compare_tust_profile(incp, :drained, 0.3, R)
        # ideal undrained (aB = 1, 1/M = 0), small kD, sealed surface
        iu = Biot(G=1e8, nu=0.3, n=0.35, rho_s=(2500 - 350) / 0.65, rho_f=1000.0, alpha=1.0, invM=0.0, kD=1e-9)
        uxu, qu = P.tust_ux0(:undrained, 0.3)
        wu = omega_for_k(iu, kt); incu = rayleigh(iu, wu; ux0=uxu, hydraulic=:sealed)
        quf = wu / real(incu.k) / sqrt(iu.G / P.density(iu))
        e3 = compare_tust_profile(incu, :undrained, 0.3, R)
        rgu = regime(iu, wu, R, LR * R)
        # undrained with compressible constituents (production M, aB), small kD: elastic Rayleigh with nu_u
        pc = production_material(kD=1e-9)
        lu = P.lame(pc) + pc.alpha^2 / pc.invM; nuu = lu / (2(lu + pc.G))
        wc = omega_for_k(pc, kt); incc = rayleigh(pc, wc; hydraulic=:sealed)
        qc = wc / real(incc.k) / sqrt(pc.G / P.density(pc))
        _, qnu = P.tust_ux0(:drained, nuu)
        @printf("  elastic nu=0.3: q = %.10f (TUST %.10f), profile max err %.2e\n", qel, q, e1)
        @printf("  pressure-free Biot: profile max err %.2e (omega/omega_c = %.1e)\n", e2, regime(pf, wp, R, LR * R).omega_over_omegac)
        @printf("  ideal undrained Biot: q = %.8f (TUST %.8f), profile max err %.2e, omega/omega_c %.1e chi_lambda %.1e\n", quf, qu, e3, rgu.omega_over_omegac, rgu.chi_lambda)
        @printf("  compressible undrained (production M): q = %.8f vs elastic nu_u = %.6f: %.8f\n", qc, nuu, qnu)
        g3["limits"] = Dict("elastic_q" => qel, "tust_q_drained" => q, "elastic_profile_err" => e1, "pressure_free_profile_err" => e2,
            "ideal_undrained_q" => quf, "tust_q_undrained" => qu, "ideal_undrained_profile_err" => e3,
            "compressible_undrained_q" => qc, "elastic_nu_u_q" => qnu, "nu_u" => nuu)
        @test abs(qel - q) < 1e-10 && e1 < 1e-10
        @test e2 < 1e-4          # O(omega/omega_c) fluid lag only
        @test abs(quf - qu) < 1e-5 && e3 < 1e-4
        @test abs(qc - qnu) < 1e-4
    end
    @testset "free field without cavity (DRM + PML)" begin
        R = 2.0
        runs = Dict{String,Any}()
        el = Elastic(G=1e8, nu=0.3, rho=2500.0); kt = 2pi / (500R)
        w = omega_for_k(el, kt); inc = rayleigh(el, w; ux0=P.tust_ux0(:drained, 0.3)[1])
        runs["elastic_LR500"] = freefield(el, w, inc; LR=500)
        iu = Biot(G=1e8, nu=0.3, n=0.35, rho_s=(2500 - 350) / 0.65, rho_f=1000.0, alpha=1.0, invM=0.0, kD=1e-8)
        wu = omega_for_k(iu, kt); incu = rayleigh(iu, wu; ux0=P.tust_ux0(:undrained, 0.3)[1])
        runs["ideal_undrained_LR500"] = freefield(iu, wu, incu; LR=500)
        pf = Biot(G=1e8, nu=0.3, n=0.35, rho_s=(2500 - 350) / 0.65, rho_f=1000.0, alpha=1.0, M=0.0, kD=1e-8)
        wp = omega_for_k(pf, kt); incp = rayleigh(pf, wp; ux0=P.tust_ux0(:drained, 0.3)[1])
        runs["pressure_free_LR500"] = freefield(pf, wp, incp; LR=500)
        pr = production_material(); k1 = 2pi / (100R)
        for hyd in (:sealed, :drained), hm in (5.0, 2.5)
            wq = omega_for_k(pr, k1; hydraulic=hyd); incq = rayleigh(pr, wq; hydraulic=hyd)
            runs["production_$(hyd)_LR100_hmax$(hm)"] = freefield(pr, wq, incq; hyd=hyd, LR=100, hmax=hm, dys=0.02)
        end
        for (name, r) in sort(collect(runs), by=first)
            @printf("  %-34s dofs %6d  interior |u-u_inc|/max|u_inc| %.2e  exterior |u_sc|/max|u_inc| %.2e  p interior %.2e\n",
                name, r.ndof, r.interior_rel, r.exterior_rel, r.p_interior_rel)
            # tolerance: spurious field below 1 % of the expected induced field (~ kR |u_inc|) and p within 1 %
            @test r.exterior_rel < 0.01 * r.kR && r.interior_rel < 0.01 * r.kR
            @test r.p_interior_rel < 0.01
        end
        g3["free_field"] = runs
    end
end
save_result("g3_rayleigh", g3)
