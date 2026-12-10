include("common.jl")
include("radial_gradient_design_runs.jl")
records=Any[]
@testset "G50 coupled displacement/flux/pressure order diagnostic" begin
    # Same radial meshes as G48. Changing only fluid/pressure degree while
    # retaining U P2 failed the coupled global gates; test U P3 as a distinct
    # hypothesis. No claim of 2D inf-sup stability follows from these cases.
    for h in (.0125,.00625,.003125)
        f=gradient_fixture(h,2;udegree=3);id="U3_F3_P2_h$h"
        println("START ",id," dofs=",f.n);flush(stdout)
        ref=gradient_reference(f,id);c=P.Constraints();o=ref.refs["8.000000000000"]
        P.fix!(c,f.ue[end][end],o.total[1]);P.fix!(c,f.fe[f.liner_elements+1][1],0.);P.fix!(c,f.fe[end][end],8o.relative)
        dm=P.DofMap(zeros(Int,2,1),zeros(Int,2,1),zeros(Int,1),f.n);T,g=P.transformation(dm,c)
        A=gradient_matrix(f;nq=9);diagnostics=Dict{String,Any}()
        x,_=P.solve_constrained(A,zeros(ComplexF64,f.n),T,g;refine=3,diagnostics)
        @test diagnostics["backward_error"]<1e-9
        metrics=gradient_metrics(f,x,ref,9);D=0.;defects=ComplexF64[];activity=0.
        for e in f.liner_elements+1:f.ne
            a,b=f.faces[e:e+1];storage=0im
            for (xi,wt) in zip(P.gauss1d(9)...)
                s=gradient_state(f,x,e,xi);weight=s.r*(b-a)*wt/2
                storage+=(f.m.alpha*(s.du+s.u/s.r)+f.m.invM*s.p)*weight
                D+=(2pi)^2*f.m.rho_f*f.m.g/f.m.kD*abs2(s.relative)*pi*weight
            end
            outward=x[f.fe[e][end]]-x[f.fe[e][1]]
            push!(defects,storage+outward);activity+=abs(storage)+abs(outward)
        end
        s=gradient_state(f,x,f.liner_elements+1,-1.);l=gradient_state(f,x,f.liner_elements,1.);o=gradient_state(f,x,f.ne,1.)
        interface=real(pi*2*(l.sr-s.sr)*conj(-im*2pi*s.u))
        outer=real(pi*8*(o.sr*conj(-im*2pi*o.u)-o.p*conj(-im*2pi*o.relative)))
        push!(records,(;id,h,dofs=f.n,metrics,diagnostics,mass_activity_percent=100sum(abs,defects)/activity,
            interface_active_percent_fixed_Darcy=100abs(interface)/5.263855775739199e-7,
            outer_active_percent_fixed_Darcy=100abs(outer-D)/5.263855775739199e-7))
        save_result("g50_radial_order_compatibility",(;cases=records,
            scope="Independent cylindrical weak form. U P3 / radial F P3 / DG P2 pressure. Fixed meshes and continuum reference. Local gradient improvement alone does not qualify a coupled formulation."))
        println("RESULT ",id," interface=",records[end].interface_active_percent_fixed_Darcy," outer=",records[end].outer_active_percent_fixed_Darcy," wall=",metrics["fixed_wall_band"]);flush(stdout)
    end
end
