include("common.jl")
include("radial_gradient_design_runs.jl")

records=Any[]
@testset "G48 raw gradient design, exact cylindrical diagnostic" begin
    # Regression protects the existing weak form before any new-order claim.
    old=radial_hydraulic_fixture(.025;fluid=:flux,pressure=:discontinuous)
    regression=gradient_fixture(.025,1;liner_elements=2)
    regression=merge(regression,(;faces=old.faces,ne=old.ne,ue=old.ue,fe=[e<=2 ? Int[] : old.f[:,e] for e in 1:old.ne],pe=[e<=2 ? Int[] : old.p[:,e] for e in 1:old.ne],n=old.n))
    A0=radial_hydraulic_matrix(old;nq=7);A1=gradient_matrix(regression;nq=7)
    @test norm(A1-A0)/norm(A0)<1e-13
    for degree in (1,2),h in (.0125,.00625,.003125)
        id="P$(degree)_uniform_h$h";f=gradient_fixture(h,degree)
        push!(records,(;id,fixture=f))
    end
    for h in (.0015625,.00078125,.000390625)
        push!(records,(;id="P1_local_h$h",fixture=gradient_fixture(h,1;profile=:wall_local)))
    end
    results=Any[]
    for item in records
        f=item.fixture;id=item.id;println("START ",id," dofs=",f.n);flush(stdout)
        ref=gradient_reference(f,id);c=P.Constraints();o=ref.refs["8.000000000000"]
        P.fix!(c,f.ue[end][end],o.total[1]);P.fix!(c,f.fe[f.liner_elements+1][1],0.);P.fix!(c,f.fe[end][end],8o.relative)
        dm=P.DofMap(zeros(Int,2,1),zeros(Int,2,1),zeros(Int,1),f.n);T,g=P.transformation(dm,c)
        A=gradient_matrix(f);diagnostics=Dict{String,Any}();x,_=P.solve_constrained(A,zeros(ComplexF64,f.n),T,g;refine=3,diagnostics)
        @test diagnostics["backward_error"]<1e-9
        metrics7=gradient_metrics(f,x,ref,7);metrics9=gradient_metrics(f,x,ref,9)
        # Direct weak-cell mass balance and shared physical flux; no pressure smoothing.
        defects=ComplexF64[];activity=0.;D=0.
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
        push!(results,(;id,pdegree=f.pdegree,profile=string(f.profile),h=f.h,dofs=f.n,metrics7,metrics9,diagnostics,
            mass_activity_percent=100sum(abs,defects)/activity,interface_active_percent_fixed_Darcy=100abs(interface)/5.263855775739199e-7,
            outer_active_percent_fixed_Darcy=100abs(outer-D)/5.263855775739199e-7,radial_faces=f.faces))
        save_result("g48_radial_gradient_design",(;cases=results,scope="Exact cylindrical 1Hz annulus diagnostic; U P2, continuous radial flux F=r*relative P(degree+1), DG pressure Pdegree. No 2D high-order stability or production qualification implied. Endpoint and quadrature maxima are samples, not rigorous supremum bounds."))
        println("RESULT ",id," wall=",metrics9["fixed_wall_band"]," power=",results[end].interface_active_percent_fixed_Darcy);flush(stdout)
    end
end
