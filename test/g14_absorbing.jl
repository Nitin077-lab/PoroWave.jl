# G14 Absorbing layer for Abaqus/Standard time domain (A5): graded velocity-proportional damping
# C = a0(d) M + a1(d) K, a0 = a0max d^m in the side/base strips (fixed outer edge), implementable through element
# properties of the UEL (uw_v2.f PROPS 11-12). Reflection measured against the PML solution on the SAME inner mesh
# and element (UWQ8), normalized by the induced field at the wall (stt, p, Delta d; liner N, M when lined).
# (a) parameter table at lambda/R = 100 and 500 (production soil, sealed, h/R = 2): L/lambda, a0max/w, m;
# (b) the chosen design (L = lambda_R, a0max = 3 w, m = 2, a1 = 0, >= 12 elements per lambda in the layer, physical
#     half-width Lx = 20 R) for the B3 materials, lambda/R = 100, 500, h/R = 2, 10, unlined and lined;
# (c) time domain (A4, HHT a = 0, dt = T/40, 14 cycles): transient UWQ8 + layer vs frequency-domain UWQ8 + PML.
# Tolerance: < 1 % of the induced field (plan target); the PML reference uncertainty (domain doubling) is recorded.
include(joinpath(@__DIR__, "common.jl"))
include(joinpath(ROOT, "scripts", "absorbing_study.jl"))

const DESIGN = (Lfac=1.0, a0fac=3.0, a1fac=0.0, mpow=2, ppw=12)

function design_run(cs; liner=false, pml=false, Lfac=DESIGN.Lfac, a0fac=DESIGN.a0fac, a1fac=DESIGN.a1fac, mpow=DESIGN.mpow, ppw=DESIGN.ppw,
                    Nth=32, solve=true)
    Lx = 20cs.R; Ly = cs.h + 20cs.R
    if pml
        return run_case(cs; Lx=Lx, Ly=Ly, Labs=40.0, Npml=10, pml=true, liner=liner, Nth=Nth)
    end
    Labs = Lfac * cs.lam; Np = max(8, ceil(Int, ppw * Lfac))
    run_case(cs; Lx=Lx, Ly=Ly, Labs=Labs, Npml=Np, a0fac=a0fac, a1fac=a1fac, mpow=mpow, liner=liner, Nth=Nth)
end
function errs(mm, mr; liner=false)
    d = Dict("stt" => relerr(mm.stt, mr.stt, mr.stt_ind), "dd" => relerr(mm.dd, mr.dd, mr.dd_ind))
    maximum(abs.(mr.p_ind)) > 0 && (d["p"] = relerr(mm.p, mr.p, mr.p_ind))     # no pore pressure on the drained path (M = 0)
    if liner
        d["N"] = maximum(abs.(mm.N .- mr.N)) / maximum(abs.(mr.N)); d["M"] = maximum(abs.(mm.M .- mr.M)) / maximum(abs.(mr.M))
    end
    d
end

g14 = Dict{String,Any}()
@testset "G14 absorbing layer" begin
    @testset "(a) parameter table" begin
        tab = Dict{String,Any}()
        for LR in (100.0, 500.0)
            cs = case_setup(soilkind=:production, LR=LR)
            mr = wall_metrics(design_run(cs; pml=true), cs.inc)
            mr2 = wall_metrics(run_case(cs; Lx=40cs.R, Ly=cs.h + 40cs.R, Labs=80.0, Npml=20, pml=true), cs.inc)
            tab["LR$(Int(LR))_pml_doubling"] = errs(mr2, mr)
            for Lfac in (0.25, 0.5, 1.0, 1.5), a0fac in (0.0, 1.0, 3.0, 10.0), mpow in (1, 2, 3)
                (mpow != 2 && !(Lfac == 1.0 && a0fac == 3.0)) && continue
                e = errs(wall_metrics(design_run(cs; Lfac=Lfac, a0fac=a0fac, mpow=mpow), cs.inc), mr)
                tab["LR$(Int(LR))_L$(Lfac)_a0$(a0fac)_m$(mpow)"] = e
            end
            @printf("  lambda/R = %g: PML doubling %.1e;  max error over (stt, p, dd) vs L/lambda (rows) and a0max/w (cols), m = 2:\n", LR,
                maximum(values(tab["LR$(Int(LR))_pml_doubling"])))
            @printf("            a0=0     a0=1     a0=3     a0=10\n")
            for Lfac in (0.25, 0.5, 1.0, 1.5)
                @printf("   L=%.2f  %s\n", Lfac, join([@sprintf("%.2e", maximum(values(tab["LR$(Int(LR))_L$(Lfac)_a0$(a)_m2"]))) for a in (0.0, 1.0, 3.0, 10.0)], "  "))
            end
            @printf("   grading m = 1/2/3 at L = lambda, a0 = 3w: %s\n", join([@sprintf("%.2e", maximum(values(tab["LR$(Int(LR))_L1.0_a03.0_m$m"]))) for m in (1, 2, 3)], " / "))
        end
        g14["table"] = tab
    end
    @testset "(b) design for the deck materials" begin
        des = Dict{String,Any}()
        for soilkind in (:production, :drained, :undrained), LR in (100.0, 500.0), hR in (2.0, 10.0), liner in (false, true)
            (liner && hR == 10.0 && soilkind !== :production) && continue
            cs = case_setup(soilkind=soilkind, LR=LR, hR=hR)
            mr = wall_metrics(design_run(cs; pml=true, liner=liner), cs.inc)
            mm = wall_metrics(design_run(cs; liner=liner), cs.inc)
            e = errs(mm, mr; liner=liner)
            des["$(soilkind)_LR$(Int(LR))_h$(Int(hR))_$(liner ? "lined" : "unlined")"] = e
            @printf("  design %-10s lambda/R=%-3g h/R=%-2g %-7s: %s\n", soilkind, LR, hR, liner ? "lined" : "unlined",
                join(["$k $(@sprintf("%.1e", v))" for (k, v) in sort(collect(e))], "  "))
            @test maximum(values(e)) < 0.01
        end
        g14["design"] = des
        g14["design_parameters"] = Dict("L_over_lambdaR" => DESIGN.Lfac, "a0max_over_omega" => DESIGN.a0fac, "a1" => DESIGN.a1fac,
            "grading_power" => DESIGN.mpow, "elements_per_lambda_in_layer" => DESIGN.ppw, "physical_half_width_over_R" => 20)
    end
    @testset "(c) time domain vs PML frequency domain" begin
        cs = case_setup(soilkind=:production, LR=100.0)
        ref = design_run(cs; pml=true, Nth=16)
        mr = wall_metrics(ref, cs.inc)
        pre = design_run(cs; Nth=16)            # assembled with the layer; reuse its mesh/constraints
        K, C, M = P.assemble_KCM(pre.mesh, pre.dm, pre.mats; ps=pre.ps)
        F0, F1, F2, _ = P.drm_force_td(pre.mesh, pre.dm, pre.mats, cs.w, cs.inc; ps=pre.ps)
        wl = Set(pre.mesh.sets[:wall]); rec = Int[]
        for e in axes(pre.mesh.E, 2)
            any(k in wl for k in pre.mesh.E[:, e]) && append!(rec, P.elemdofs(pre.dm, pre.mesh.E[:, e], pre.mats[pre.mesh.mat[e]]))
        end
        rec = unique(rec); nper = 40; Tp = 2pi / cs.w
        times, H = P.integrate_hht(K, C, M, pre.T, F0, F1, F2; omega=cs.w, dt=Tp / nper, nsteps=14nper, Tr=2Tp, record=rec)
        z = P.harmonic_extract(times, H, cs.w; ncyc=2, nper=nper)
        xt = zeros(ComplexF64, pre.dm.n); xt[rec] .= z
        mt = wall_metrics((mesh=pre.mesh, wall=P.wall_fields(pre.mesh, pre.dm, pre.mats, xt; ps=pre.ps), liner=nothing), cs.inc)
        e_td = errs(mt, mr); e_fd = errs(wall_metrics(pre, cs.inc), mr)
        g14["time_domain_vs_pml"] = Dict("td_layer_vs_fd_pml" => e_td, "fd_layer_vs_fd_pml" => e_fd)
        @printf("  time domain (dt = T/40, 14 cycles) UWQ8 + layer vs FD UWQ8 + PML: %s  (FD layer alone: %s)\n",
            join(["$k $(@sprintf("%.1e", v))" for (k, v) in sort(collect(e_td))], "  "), join(["$k $(@sprintf("%.1e", v))" for (k, v) in sort(collect(e_fd))], "  "))
        @test maximum(values(e_td)) < 0.01
    end
end
save_result("g14_absorbing", g14)
