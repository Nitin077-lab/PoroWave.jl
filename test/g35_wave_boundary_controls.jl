include("common.jl")
include("conservative_wave_runs.jl")
records=Any[]
@testset "G35 separate time and remote-boundary controls" begin
    # Same dx and dt: short absorbing domain against a doubled domain with
    # a reflective remote end whose physical return cannot reach the receiver.
    for mode in (1,2)
        traces=Any[]
        for (L,nx,right) in ((8.,160,:radiation),(16.,320,:free))
            f=wave_fixture(nx,mode;L,right);tf=10/f.speed
            ns=ceil(Int,tf/((L/nx)/(8maximum(f.continuum.speeds))));dt=tf/ns
            h=P.integrate_conservative_radiating(f.K,f.C,f.M,f.T,f.Cr;dt,nsteps=ns,q0=f.q0,v0=f.v0)
            o=wave_observe(f,h;window_boundary=8.);push!(traces,o)
            println("domain mode=",mode," L=",L," ",o.metrics);flush(stdout)
        end
        a,b=traces
        speed=wave_fixture(1,mode).speed
        ret=findall(t->abs(t-9/speed)<1.2/speed,a.times)
        # Fixed analytic incident maxima as denominator; no fitted phase/amplitude.
        du=maximum(abs.(a.u[ret]-b.u[ret]))/maximum(abs,b.ue)
        dp=maximum(abs.(a.p[ret]-b.p[ret]))/maximum(abs,b.pe)
        row=(;mode,boundary_induced_U=du,boundary_induced_p=dp,short=a.metrics,long=b.metrics)
        push!(records,row);println(row);flush(stdout)
        @test du<.001
        @test dp<.001
        save_result("g35_wave_boundary_controls",Dict("domains"=>records))
    end
    # Fixed mesh, independently halved dt. This does not change dx or reference.
    f=wave_fixture(160,2);rows=Any[]
    for factor in (4,8,16)
        tf=10/f.speed;ns=ceil(Int,tf/((f.L/f.nx)/(factor*maximum(f.continuum.speeds))));dt=tf/ns
        h=P.integrate_conservative_radiating(f.K,f.C,f.M,f.T,f.Cr;dt,nsteps=ns,q0=f.q0,v0=f.v0)
        o=wave_observe(f,h);r=(;factor,dt,metrics=o.metrics);push!(rows,r);println(r);flush(stdout)
    end
    @test rows[end].metrics.U_L2<rows[1].metrics.U_L2/5
    @test rows[end].metrics.p_L2<rows[1].metrics.p_L2
    save_result("g35_wave_boundary_controls",Dict("domains"=>records,"fixed_mesh_time"=>rows,
        "scope"=>"Normal lossless fast/slow pulses; same dx/dt doubled-domain control and separate dt refinement. No oblique or Rayleigh claim."))
end
