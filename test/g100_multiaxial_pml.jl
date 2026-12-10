# G100 absorbing layers of the layered earthquake model, revision R1 (Dec 2026).
# A lined tunnel (R = 2 m, H = 4 m) in a soft layered profile over a stiffer half-space (G/G0 = 0.25, 0.5, 0.75 in
# 4 m layers over G0, damping 6, 4, 2 %, G0 below 12 m), vertical SV from the layered column (outcrop control; the
# column spans every mesh row down to the base of the box, so the DRM layer is inside it). Two cases, the two worst of
# the production diagnostic: undrained sand at 0.05 Hz and the pressure-free (drained) model at 1 Hz.
# Narrow box (DRM half-width 16 m, 16 m absorbing layers): only the number of element layers across the absorbing
# layer changes (16, 32, 64), so the discretized interior problem is the same. Wide box (half-width 48 m): reference
# with the classical layer, which is insensitive to the layer refinement there. Error measure: the complex moment
# distribution M(theta) around the lining, max |M_a - M_b| / max |M_ref|.
#  (a) multiaxial layer (solver default ratio 0.02): 16 vs 64 layers below 0.5 %, 32 vs 64 below 0.1 %;
#  (b) narrow multiaxial (64 layers) vs wide classical below 0.5 %;
#  (c) ratio 0.05 vs 0.02 (64 layers) below 0.5 %;
#  (d) the classical layer in the narrow box is recorded (spread over 16-64 layers, error against the wide box);
#      no claim is made for it;
#  (e) design_body_pml refuses ratio < 0 or >= 1; ratio 0 reproduces the classical stretch bitwise; ratio p gives
#      s_x + p (s_y - 1), s_y + p (s_x - 1).
include(joinpath(@__DIR__, "common.jl"))

g100 = Dict{String,Any}()
@testset "G100 multiaxial PML of the layered earthquake model" begin
    G, nu, n = 60e6, 0.3, 0.38; Ks, Kf = 36e9, 2.2e9
    Kd = 2G * (1 + nu) / (3(1 - 2nu)); a = 1 - Kd / Ks; M = 1 / (n / Kf + (a - n) / Ks)
    sand(kD) = Biot(G=G, nu=nu, n=n, rho_s=2650.0, rho_f=1000.0, alpha=a, M=M, kD=kD)
    pressure_free(kD) = (s = sand(kD); Biot(s.G, s.nu, s.n, s.rho_s, s.rho_f, s.alpha, Inf, kD, s.g, s.tau, s.inertia))
    liner = Elastic(E=100 * 2G * (1 + nu), nu=0.2, rho=2500.0)
    hyd = Dict(:wall => :sealed, :surface => :sealed)
    kw(np, half) = P.eq_mesh_kwargs(; R=2.0, H=4.0, tl=0.1, Nth=32, Nl=2, hmax=1.0, dr_wall=2.0 / 25, a=half, d=16.0,
                                    Lx=half + 8.0, Ly=20.0, Lpml=16.0, Npml=np, hydraulics=hyd, yrows=[-4.0, -8.0, -12.0])
    GGof(yc) = yc > -4 ? (0.25, 0.06) : yc > -8 ? (0.5, 0.04) : yc > -12 ? (0.75, 0.02) : (1.0, 0.01)
    function Mfield(soil, np, half, f, ratio)
        md0 = P.fd_model(; soil, liner, meshkw=kw(np, half), hydraulics=hyd)
        yl = P.mesh_ylines(md0)
        mats = Any[(q = GGof((yl[i] + yl[i+1]) / 2); EQBiot(soil, q[1] * soil.G, q[2])) for i in 1:length(yl)-1]
        col = BiotColumn(yl, 1, mats, soil)
        md = P.set_layered(md0, col)
        w = 2pi * f; inc = P.ColumnField(P.column_solve(col, w; control=:outcrop))
        old = P.FD_PML_RATIO[]
        P.FD_PML_RATIO[] = ratio
        try
            x = P.fd_solve(md, w, inc); y = P.fd_observe(md, x, inc)
            lay = P.obs_layout(md, zeros(ComplexF64, md.dm.n))
            ComplexF64.(y[lay.M])
        finally
            P.FD_PML_RATIO[] = old
        end
    end
    err(a, b, ref) = maximum(abs.(a .- b)) / maximum(abs, ref)
    @test P.FD_PML_RATIO[] == 0.02
    for (lab, soil, f) in (("undrained_0.05Hz", sand(1e-7), 0.05), ("pressure_free_1Hz", pressure_free(1e-5), 1.0))
        d = Dict{String,Any}()
        wide = Mfield(soil, 16, 48.0, f, 0.0)
        Mn = Dict((r, np) => Mfield(soil, np, 16.0, f, r) for r in (0.0, 0.02), np in (16, 32, 64))
        M2 = Mfield(soil, 64, 16.0, f, 0.05)
        for r in (0.0, 0.02), np in (16, 32, 64)
            d["peak_ratio_$(r)_$(np)"] = maximum(abs, Mn[(r, np)])
            d["err_wide_ratio_$(r)_$(np)"] = err(Mn[(r, np)], wide, wide)
        end
        d["peak_wide_classical"] = maximum(abs, wide)
        d["peak_ratio_0.05_64"] = maximum(abs, M2)
        d["mpml_16_vs_64"] = err(Mn[(0.02, 16)], Mn[(0.02, 64)], Mn[(0.02, 64)])
        d["mpml_32_vs_64"] = err(Mn[(0.02, 32)], Mn[(0.02, 64)], Mn[(0.02, 64)])
        d["ratio_0.05_vs_0.02"] = err(M2, Mn[(0.02, 64)], Mn[(0.02, 64)])
        d["classical_16_vs_64"] = err(Mn[(0.0, 16)], Mn[(0.0, 64)], wide)
        d["classical_32_vs_64"] = err(Mn[(0.0, 32)], Mn[(0.0, 64)], wide)
        g100[lab] = d
        @printf("  %-18s multiaxial 16/32 vs 64: %.1e %.1e; vs wide: %.1e %.1e %.1e; 0.05 vs 0.02: %.1e | classical 16/32 vs 64: %.1e %.1e; vs wide: %.1e %.1e %.1e\n",
                lab, d["mpml_16_vs_64"], d["mpml_32_vs_64"], d["err_wide_ratio_0.02_16"], d["err_wide_ratio_0.02_32"], d["err_wide_ratio_0.02_64"],
                d["ratio_0.05_vs_0.02"], d["classical_16_vs_64"], d["classical_32_vs_64"], d["err_wide_ratio_0.0_16"], d["err_wide_ratio_0.0_32"],
                d["err_wide_ratio_0.0_64"])
        @test d["mpml_16_vs_64"] < 5e-3
        @test d["mpml_32_vs_64"] < 1e-3
        @test d["err_wide_ratio_0.02_64"] < 5e-3
        @test d["ratio_0.05_vs_0.02"] < 5e-3
    end
    # (e)
    s = sand(1e-7)
    @test_throws ArgumentError P.design_body_pml(s, 2pi; x0=8.0, y0=-10.0, L=8.0, multiaxial=-0.1)
    @test_throws ArgumentError P.design_body_pml(s, 2pi; x0=8.0, y0=-10.0, L=8.0, multiaxial=1.0)
    p0 = P.design_body_pml(s, 2pi; x0=8.0, y0=-10.0, L=8.0)
    pc = P.PML(p0.x0, p0.y0, p0.Lx, p0.Ly, p0.beta, p0.m)
    pts = [(9.3, -2.0), (3.0, -14.5), (12.1, -16.7), (-15.9, -17.9), (0.0, 0.0), (12.0, 0.0)]
    @test all(p0(x, y) === pc(x, y) for (x, y) in pts)
    pm = P.design_body_pml(s, 2pi; x0=8.0, y0=-10.0, L=8.0, multiaxial=0.1)
    @test all((q = pc(x, y); pm(x, y) == (q[1] + 0.1 * (q[2] - 1), q[2] + 0.1 * (q[1] - 1))) for (x, y) in pts)
end
save_result("g100_multiaxial_pml", g100)
