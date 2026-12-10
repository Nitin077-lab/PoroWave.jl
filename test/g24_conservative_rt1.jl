include("common.jl")
include("closed_form_runs.jl")
include("conservative_runs.jl")
records=Any[]
@testset "G24 RT1 accuracy and conservative limits" begin
    m=P.production_material(); omega=2pi; L=20.
    delta=sqrt(2P.diffusivity(m)/omega)
    base=sort(-cumsum(vcat([0.],P.twosided_steps(L,delta/10,delta/10,1.08,.5))))
    base[1]=-L; base[end]=0.
    for top in (:drained,:sealed)
        rows=Any[]
        for level in (1,2,4,8)
            lines=vcat([base[e]+j*(base[e+1]-base[e])/level for e in 1:length(base)-1 for j in 0:level-1],[0.])
            row=rt_column(m,omega,L,lines,top;order=1)
            push!(rows,row);println(top," ",row);flush(stdout)
            @test row.closure<1e-6
            @test row.face_jump<1e-17
            @test row.power_defect_relative<1e-5
        end
        @test rows[end].pressure_L2_relative<rows[1].pressure_L2_relative/30
        @test rows[end].discharge_L2_relative<rows[1].discharge_L2_relative/30
        push!(records,(;case="production RT1",top,rows))
    end
    # Parameter sweeps have fixed, resolved dimensionless geometry. These are
    # numerical robustness checks, not a uniform inf-sup proof.
    for invM in (.2,1e-5,0.), kd in (.1,1e-5), top in (:drained,:sealed)
        mat=Biot(G=2.,nu=.25,n=.3,rho_s=2.,rho_f=1.,alpha=1.,invM=invM,kD=kd,g=1.,tau=1.4)
        # The closed-form modal reference uses M explicitly; skip that helper
        # in the exactly incompressible limit, audit equilibrium/energy directly.
        lines=collect(range(-1.,0.;length=65)); mesh=column_mesh(lines)
        dm=P.conservative_rt1_dofs(mesh);c=P.Constraints()
        for k in axes(mesh.X,2);P.fix!(c,dm.U[1,k]);end
        for k in mesh.sets[:base];P.fix!(c,dm.U[2,k],1e-6);end
        for owners in dm.owners
            length(owners)==1 || continue
            e,j=only(owners);j==3 && top==:drained && continue
            for d in dm.F[2j-1:2j,e];P.fix!(c,d);end
        end
        A=P.conservative_matrix(mesh,dm,[mat],1.;ps=2.)
        T,g=P.conservative_transformation(dm,c);z,_=P.solve_constrained(A,zeros(ComplexF64,dm.n),T,g;refine=3)
        a=P.conservative_audit(mesh,dm,z,[mat],1.;ps=2.)
        reaction=-P.accurate_residual(A,z,zeros(ComplexF64,dm.n))
        ds=vec(dm.U[:,mesh.sets[:base]]); power=real(dot(-im*z[ds],reaction[ds]))/2
        # For incompressible sealed columns true flux/storage may both vanish;
        # test absolute balance, never divide by a vanishing activity norm.
        @test maximum(abs,a.defect)<1e-15
        @test a.face_jump<1e-17
        @test all(isfinite,z)
        @test abs(power-a.darcy_power)<1e-20
        push!(records,(;case="parameter sweep",invM,kD=kd,top,maximum_defect=maximum(abs,a.defect),
            activity=a.activity,power,darcy=a.darcy_power,max_pressure=maximum(abs,2z[dm.P])))
    end
end
save_result("g24_conservative_rt1",Dict("cases"=>records,"scope"=>"Full dynamic harmonic Q9/RT1/DGQ1 prototype. Raw pressure/discharge versus same-model analytic column; separate incompressible/low-conductivity finite-mesh checks, not a stability theorem or continuum error bound."))
