include("common.jl")
include("annulus_hydraulic_runs.jl")
include("radial_hydraulic_runs.jl")
const FIXED_DARCY=5.263855775739199e-7
records=Any[]
@testset "M4.I03 independent exact cylindrical interface power" begin
    for fluid in (:relative,:flux),h in (.025,.0125,.00625,.003125)
        f=radial_hydraulic_fixture(h;fluid,pressure=:discontinuous)
        ref=radial_hydraulic_reference(f);run=radial_hydraulic_solve(f,ref);omega=2*pi
        function state(e,xi)
            a,b=f.faces[e:e+1];radius=(a+b)/2+(b-a)*xi/2
            N,dN=radial_basis(xi);dN=dN*2/(b-a)
            u=sum(N.*run.x[f.ue[e]]);du=sum(dN.*run.x[f.ue[e]])
            m=e>2 ? f.m : f.liner;p=e>2 ? f.m.G*sum([(1-xi)/2,(1+xi)/2].*run.x[f.p[:,e]]) : 0im
            elastic=(P.lame(m)+2m.G)*du+P.lame(m)*u/radius
            sr=elastic-(m isa Biot ? m.alpha*p : 0im)
            rel=e>2 ? sum(N.*run.x[f.f[:,e]])/(fluid==:flux ? radius : 1.) : 0im
            (;radius,u,du,p,elastic,sr,rel)
        end
        soil=state(3,-1.);liner=state(2,1.);inner=state(1,-1.);outer=state(f.ne,1.)
        power_s=-pi*soil.radius*soil.sr*conj(-im*omega*soil.u)
        power_l=pi*liner.radius*liner.sr*conj(-im*omega*liner.u)
        power_inner=-pi*inner.radius*inner.sr*conj(-im*omega*inner.u)
        power_outer=pi*outer.radius*(outer.sr*conj(-im*omega*outer.u)-outer.p*conj(-im*omega*outer.rel))
        D=0.
        for e in 3:f.ne,(xi,wt) in zip(P.gauss1d(7)...)
            q=state(e,xi);D+=omega^2*f.m.rho_f*f.m.g/f.m.kD*abs2(q.rel)*pi*q.radius*wt*(f.faces[e+1]-f.faces[e])/2
        end
        exact=ref.refs["2.000000000000"].total
        elastic_error=soil.elastic-(exact[4]+f.m.alpha*exact[3]);pressure_error=-f.m.alpha*(soil.p-exact[3])
        factor=-pi*soil.radius*conj(-im*omega*exact[1])
        record=(;fluid=string(fluid),h,interface_power_W_per_m=power_s+power_l,
            interface_active_percent_fixed_Darcy=100abs(real(power_s+power_l))/FIXED_DARCY,
            soil_power_W_per_m=power_s,liner_power_W_per_m=power_l,inner_power_W_per_m=power_inner,
            outer_power_W_per_m=power_outer,Darcy_W_per_m=D,outer_active_percent_fixed_Darcy=100abs(real(power_outer)-D)/FIXED_DARCY,
            soil_traction_error_Pa=soil.sr-exact[4],soil_elastic_traction_error_Pa=elastic_error,soil_pressure_traction_error_Pa=pressure_error,
            elastic_traction_error_power_W_per_m=factor*elastic_error,pressure_traction_error_power_W_per_m=factor*pressure_error,
            interface_U_error_m=soil.u-exact[1],soil_p_error_Pa=soil.p-exact[3],liner_traction_jump_Pa=liner.sr-soil.sr,
            linear_solver=run.diagnostics,
            scope="Independent 1D radial weak discretization with exact cylindrical geometry, relative P2 or flux P2/r and DG P1 pressure. Raw endpoint tractions. This is a diagnostic of radial approximation, not a replacement 2D solver.")
        push!(records,record);save_result("g46_radial_interface_power",(;cases=records,fixed_Darcy_W_per_m=FIXED_DARCY))
        println("RADIAL_POWER ",fluid," h=",h," interface_percent=",record.interface_active_percent_fixed_Darcy,
            " elastic_power=",record.elastic_traction_error_power_W_per_m," pressure_power=",record.pressure_traction_error_power_W_per_m);flush(stdout)
        @test run.diagnostics["backward_error"]<1e-9
        @test abs(soil.u-liner.u)<1e-15
        @test abs(elastic_error+pressure_error-(soil.sr-exact[4]))<1e-9
    end
end
