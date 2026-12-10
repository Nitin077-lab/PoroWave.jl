include("common.jl")
include("conservative_wave_runs.jl")
records=Any[]
@testset "G33 continuum pulses and normal-incidence reflection" begin
    for mode in (1,2),right in (:radiation,:free,:fixed)
        ns=right==:radiation ? (40,80,160) : (160,)
        for nx in ns
            f=wave_fixture(nx,mode;right)
            @test norm(f.continuum.Z*(f.continuum.R\f.continuum.Z)-f.continuum.H)/norm(f.continuum.H)<1e-12
            @test minimum(eigvals(Symmetric(f.continuum.Z)))>0
            tf=10/f.speed;dt0=(f.L/nx)/(8maximum(f.continuum.speeds));nsteps=ceil(Int,tf/dt0);dt=tf/nsteps
            run=P.integrate_conservative_radiating(f.K,f.C,f.M,f.T,f.Cr;dt,nsteps,q0=f.q0,v0=f.v0)
            obs=wave_observe(f,run);v=obs.metrics
            row=(;mode,right,nx,dt,nsteps,speed=f.speed,metrics=v)
            push!(records,row);println(row);flush(stdout)
            save_result("g33_conservative_waves",Dict("cases"=>records,"scope"=>"Lossless normal-incidence continuum fast/slow pulse. Not Rayleigh, viscous or oblique qualification."))
            save_result("g33_trace_$(mode)_$(right)_$(nx)",obs)
            @test v.energy_identity<1e-7
            @test v.energy_quadrature<1e-10
            @test v.cell_defect<1e-12
            @test v.face_jump<1e-14
            @test v.Darcy==0
            if right==:radiation && nx==160
                @test v.U_L2<.01
                @test v.p_L2<.01
                @test v.U_return_amplitude<.01
                @test v.p_return_amplitude<.01
            elseif right!=:radiation
                @test .95<v.U_return_amplitude<1.05
                @test .95<v.p_return_amplitude<1.05
                @test v.U_L2<.03
                @test v.p_L2<.04
            end
        end
    end
    for mode in (1,2)
        rows=filter(r->r.mode==mode && r.right==:radiation,records)
        @test rows[end].metrics.U_L2<rows[1].metrics.U_L2/3
        @test rows[end].metrics.p_L2<rows[1].metrics.p_L2/3
    end
    m=Biot(G=2.,nu=.25,n=.3,rho_s=2.,rho_f=1.,alpha=.8,invM=.2,kD=.1)
    @test_throws ArgumentError P.conservative_normal_impedance(m)
    dimensional=P.production_material(;kD=Inf)
    z=P.conservative_normal_impedance(dimensional)
    @test z.R[2,2]==dimensional.rho_f*dimensional.tau/dimensional.n
    @test norm(z.Z*(z.R\z.Z)-z.H)/norm(z.H)<1e-12
end
