# A5 absorbing-layer study (frequency domain, exact representation of the viscous layer): reflection of the graded
# layer measured as the change of the wall/liner quantities relative to the PML solution on the same inner mesh,
# normalized by the induced field (total - incident) at the wall. Usage: julia --project=. scripts/absorbing_study.jl
using PoroWave, LinearAlgebra, Printf, JSON3
const P = PoroWave

"Wall/liner quantities and induced normalizers."
function wall_metrics(res, inc)
    wf = res.wall; mesh = res.mesh
    inc_stt = ComplexF64[]; inc_p = ComplexF64[]; inc_ur = ComplexF64[]
    yc = mesh.info[:yc]
    for k in mesh.sets[:wall]
        f = field(inc, mesh.X[1, k], mesh.X[2, k]); th = atan(mesh.X[2, k] - yc, mesh.X[1, k])
        push!(inc_stt, P.polar(f.st, th)[2]); push!(inc_p, f.p); push!(inc_ur, P.polarvec(f.U, th)[1])
    end
    (; stt=wf.stt, p=wf.p, dd=P.diametral(wf.ur), stt_ind=wf.stt .- inc_stt, p_ind=wf.p .- inc_p,
       dd_ind=P.diametral(wf.ur) .- P.diametral(inc_ur), N=res.liner === nothing ? nothing : res.liner.N,
       M=res.liner === nothing ? nothing : res.liner.M)
end
relerr(a, b, ind) = maximum(abs.(a .- b)) / maximum(abs.(ind))

function case_setup(; soilkind=:production, LR=100.0, hR=2.0, R=2.0)
    soilb = soilkind === :production ? production_material() :
            soilkind === :drained ? Biot(G=1e8, nu=0.3, n=0.35, rho_s=(2500 - 350) / 0.65, rho_f=1000.0, alpha=1.0, M=0.0, kD=1e-8) :
            Biot(G=1e8, nu=0.3, n=0.35, rho_s=(2500 - 350) / 0.65, rho_f=1000.0, alpha=1.0, M=1e11, kD=1e-9)   # = uel_v2 deck (ii)
    w = omega_for_k(soilb, 2pi / (LR * R); hydraulic=:sealed)
    inc = rayleigh(soilb, w; hydraulic=:sealed, ux0=1.0)
    (; soilb, w, inc, k=real(inc.k), lam=LR * R, R, h=hR * R)
end

function run_case(cs; Lx, Ly, Labs, Npml, a0fac=0.0, a1fac=0.0, mpow=2, pml=false, Nth=32, liner=false, hmax=nothing, a=nothing, d=nothing)
    R, h = cs.R, cs.h
    a === nothing && (a = 4R); d === nothing && (d = h + 4R)
    hmax === nothing && (hmax = min(cs.lam / 20, 20.0))
    mk = (R=R, h=h, Nth=Nth, hmax=hmax, a=a, d=d, Lx=Lx, Ly=Ly, Lpml=Labs, Npml=Npml, dr_wall=R / 50, tl=liner ? 0.05R : 0.0, Nl=2)
    soil = UWQ8(cs.soilb)
    lin = liner ? ElasticQ8R(Elastic(E=26e9, nu=0.2, rho=2500.0)) : nothing
    if pml
        pm = design_pml(x0=Lx, y0=-Ly, L=Labs, k=cs.k, xref=Lx)
        res = P.run_tunnel(soil=soil, liner=lin, omega=cs.w, inc=cs.inc, meshkw=mk, pml=pm, q8=true, verbose=false)
    else
        setup = P.absorbing_setup(a0max=a0fac * cs.w, a1max=a1fac / cs.w, m=mpow)
        res = P.run_tunnel(soil=soil, liner=lin, omega=cs.w, inc=cs.inc, meshkw=mk, pml=nothing, q8=true, verbose=false,
                           extra_mats=Any[], setup! =setup)
    end
    res
end

if abspath(PROGRAM_FILE) == @__FILE__
    out = Dict{String,Any}()
    for (soilkind, LR) in ((:production, 100.0), (:production, 500.0))
        cs = case_setup(soilkind=soilkind, LR=LR)
        lam = cs.lam
        @printf("== %s lambda/R = %g: lambda = %.1f m, f = %.4f Hz\n", soilkind, LR, lam, cs.w / 2pi)
        Lx = 40.0; Ly = cs.h + 40.0
        ref = run_case(cs; Lx=Lx, Ly=Ly, Labs=40.0, Npml=10, pml=true)
        mr = wall_metrics(ref, cs.inc)
        # PML convergence (domain doubling) as the reference uncertainty
        ref2 = run_case(cs; Lx=2Lx, Ly=cs.h + 2 * 40.0, Labs=80.0, Npml=20, pml=true)
        m2 = wall_metrics(ref2, cs.inc)
        @printf("   PML doubling: stt %.2e  p %.2e  dd %.2e (of induced)\n", relerr(m2.stt, mr.stt, mr.stt_ind), relerr(m2.p, mr.p, mr.p_ind), relerr(m2.dd, mr.dd, mr.dd_ind))
        for Lfac in (0.25, 0.5, 1.0), a0fac in (1.0, 3.0, 10.0), mpow in (2,)
            Labs = Lfac * lam; Np = max(8, ceil(Int, Labs / (lam / 12)))
            r = run_case(cs; Lx=Lx, Ly=Ly, Labs=Labs, Npml=Np, a0fac=a0fac, mpow=mpow)
            mm = wall_metrics(r, cs.inc)
            e = (stt=relerr(mm.stt, mr.stt, mr.stt_ind), p=relerr(mm.p, mr.p, mr.p_ind), dd=relerr(mm.dd, mr.dd, mr.dd_ind))
            @printf("   Labs %.2f lam (%3d el) a0max %5.1f w m=%d: stt %.2e  p %.2e  dd %.2e  (dofs %d)\n", Lfac, Np, a0fac, mpow, e.stt, e.p, e.dd, r.ndof)
            out["$(soilkind)_LR$(Int(LR))_L$(Lfac)_a0$(a0fac)_m$(mpow)"] = e
        end
        # no damping, fixed boundary at the same distance (reflecting control)
        r = run_case(cs; Lx=Lx, Ly=Ly, Labs=lam / 2, Npml=12, a0fac=0.0)
        mm = wall_metrics(r, cs.inc)
        @printf("   undamped control (fixed box at Lx + lam/2): stt %.2e  p %.2e  dd %.2e\n", relerr(mm.stt, mr.stt, mr.stt_ind), relerr(mm.p, mr.p, mr.p_ind), relerr(mm.dd, mr.dd, mr.dd_ind))
    end
end
