include("common.jl")
include("closed_form_runs.jl")
include("conservative_runs.jl")
records=Any[]


@testset "G23 conservative full-dynamic prototype" begin
    # Genuine 2-D manufactured solution on nonaffine bilinear quadrilaterals.
    # Build distorted corner grid then put mid/center nodes on the bilinear map.
    mesh=P.rect_mesh(0.,1.,0.,1.,3,2)
    for k in unique(vec(mesh.E[1:4,:]))
        xx,yy=mesh.X[:,k]; mesh.X[:,k]=[xx+0.07sinpi(xx)*sinpi(yy),yy+0.04sinpi(xx)*sinpi(yy)]
    end
    for e in axes(mesh.E,2)
        nodes=mesh.E[:,e]
        for (j,(a,b)) in enumerate(P.RT_EDGES); mesh.X[:,nodes[j+4]]=(mesh.X[:,nodes[a]]+mesh.X[:,nodes[b]])/2; end
        mesh.X[:,nodes[9]]=sum(mesh.X[:,nodes[1:4]];dims=2)[:]/4
    end
    m=Biot(G=2.,nu=.25,n=.3,rho_s=2.,rho_f=1.,alpha=.8,M=5.,kD=.1,g=1.,tau=1.4)
    dm=P.conservative_dofs(mesh); omega=1.3; ps=2.; c=P.Constraints(); rhs=zeros(ComplexF64,dm.n)
    ufun(x,y)=ComplexF64[.02x+.01y,-.03x+.04y]
    rf=ComplexF64[.01,-.02]; pf=-m.alpha*.06/m.invM
    boundary=unique(vcat(values(mesh.sets)...))
    for k in boundary, j in 1:2; P.fix!(c,dm.U[j,k],ufun(mesh.X[:,k]...)[j]); end
    for owners in dm.owners
        length(owners)==1 || continue
        e,j=only(owners); a,b=P.RT_EDGES[j]; X=mesh.X[:,mesh.E[:,e]]; edge=X[:,b]-X[:,a]
        flux=sum(rf.*[edge[2],-edge[1]])
        P.fix!(c,dm.F[j,e],flux)
    end
    # Independent analytic body force; no matrix multiplication to construct load.
    for e in axes(mesh.E,2)
        nodes=mesh.E[:,e]; X=mesh.X[:,nodes]
        for (xi,eta,w) in P.gauss2d(6)
            R,_,N,_,dj=P.rt0_values(X,xi,eta); pos=X*N; u=ufun(pos...)
            fu=-omega^2*(P.density(m)*u+m.rho_f*rf)
            fr=-omega^2*m.rho_f*u-(omega^2*m.tau*m.rho_f/m.n+im*omega*m.rho_f*m.g/m.kD)*rf
            for a in 1:9,j in 1:2; rhs[dm.U[j,nodes[a]]]+=fu[j]*N[a]*w*dj; end
            rhs[dm.F[:,e]]+=transpose(R)*fr.*dm.signs[:,e]*w*dj
        end
    end
    A=P.conservative_matrix(mesh,dm,[m],omega;ps,nq=6); T,g=P.conservative_transformation(dm,c)
    z,_=P.solve_constrained(A,rhs,T,g;refine=3)
    eu=er=ep=0.
    for e in axes(mesh.E,2),(xi,eta,_) in P.gauss2d(5)
        f=P.conservative_fields(mesh,dm,z,e,xi,eta;ps)
        eu=max(eu,norm(f.U-ufun(f.position...))); er=max(er,norm(f.r-rf)); ep=max(ep,abs(f.p-pf))
    end
    au=P.conservative_audit(mesh,dm,z,[m],omega;ps)
    @test eu<1e-11
    @test er<1e-11
    @test ep<1e-10
    @test au.face_jump<1e-15
    @test maximum(abs,au.defect)<1e-14
    push!(records,(;case="2D bilinear manufactured",U_error=eu,r_error=er,p_error=ep,face_jump=au.face_jump))
    @test_throws ErrorException P.conservative_matrix(mesh,dm,[m],0.;ps)
    @test_throws ErrorException P.conservative_matrix(mesh,dm,[m],omega;ps=0.)
    bad=deepcopy(mesh);bad.X[1,bad.E[5,1]]+=.001
    @test_throws ErrorException P.conservative_dofs(bad)

    for (name,mat,om,L,base) in (("dimensionless",m,1.,1.,collect(range(-1.,0.;length=17))),
                               ("production",P.production_material(),2pi,20.,Float64[]))
        if isempty(base)
            delta=sqrt(2P.diffusivity(mat)/om)
            base=sort(-cumsum(vcat([0.],P.twosided_steps(L,delta/10,delta/10,1.08,.5))))
            base[1]=-L; base[end]=0.
        end
        for top in (:drained,:sealed)
            rows=Any[]
            for level in (1,2,4,8)
                lines=vcat([base[e]+j*(base[e+1]-base[e])/level for e in 1:length(base)-1 for j in 0:level-1],[0.])
                row=rt_column(mat,om,L,lines,top)
                push!(rows,row); println(name," ",top," ",row);flush(stdout)
                @test row.closure<1e-6
                @test row.face_jump<1e-17
                @test row.power_defect_relative<1e-5
                @test row.kinetic_energy>=0 && row.fluid_energy>=0 && row.skeleton_energy>=0
            end
            @test rows[end].pressure_L2_relative<rows[1].pressure_L2_relative/4
            @test rows[end].discharge_L2_relative<rows[1].discharge_L2_relative/4
            push!(records,(;case=name,top,rows))
        end
    end
end
save_result("g23_conservative",Dict("cases"=>records,"scope"=>"Experimental bilinear Q9/RT0/P0 harmonic Biot. Raw discontinuous pressure; full inertia and physical Darcy loss. Closure uses each mesh's storage/outflow activity; field errors use analytic reference. No transient, PML, liner, incompressible-limit stability or production readiness claim."))
