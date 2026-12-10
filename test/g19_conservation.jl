include(joinpath(@__DIR__,"common.jl"))
rows=[]
@testset "G19 mixed harmonic energy and global fluid storage" begin
    for invM in (0.,0.1,2.), tau in (1.,2.), kD in (0.005,0.5), shp in (:Q9,:Q8), driven in (false,true)
        mesh=rect_mesh(0.,1.,0.,1.,3,3); shp==:Q8 && (mesh=q8mesh(mesh))
        m=Biot(G=1.,nu=.3,n=.3,rho_s=2.,rho_f=1.,alpha=.8,invM=invM,kD=kD,g=1.,tau=tau)
        dm=P.build_dofs(mesh,[m]); w=1.3; ps=2.7
        A=P.assemble(mesh,dm,[m],w;ps=ps)
        f=zeros(ComplexF64,dm.n)
        for k in axes(mesh.X,2)
            xx,yy=mesh.X[:,k]
            f[dm.U[1,k]]=0.01cis(xx+yy); f[dm.W[2,k]]=0.02cis(2xx-yy)
        end
        c=P.Constraints()
        for k in mesh.sets[:left]
            P.fixnode!(c,dm,k,driven ? (U=[.003+.002im,0im],W=[.001im,0im],P=0im) : nothing)
        end
        T,g=P.transformation(dm,c); x,_=P.solve_constrained(A,f,T,g;refine=2)
        budget=P.harmonic_budget(mesh,dm,[m],x,w;ps=ps,nq=4)
        reaction=A*x-f
        power=P.harmonic_mechanical_power(dm,x,f+reaction,w)
        error=abs(power-budget.darcy)/budget.darcy
        @test error<2e-10
        @test budget.strain>=0 && budget.fluid>=0 && budget.kinetic>=0 && budget.darcy>0
        @test abs(budget.storage_integral)<1e-10
        # Independent quadrature vs assembled energy: pressure sign in saddle K is not used naively.
        K,C,M=P.assemble_KCM(mesh,dm,[m];ps=ps)
        @test abs(budget.kinetic-w^2/4*real(dot(x,M*x)))<1e-10
        @test abs(budget.stored-real(dot(x,K*x))/4)<1e-10
        @test norm(transpose(T)*reaction)<1e-10
        push!(rows,(;invM,tau,kD,shape=string(shp),driven,power_relative_error=error,
                    storage_integral=budget.storage_integral,storage_l2=budget.storage_l2,darcy=budget.darcy))
    end
end
save_result("g19_conservation",Dict("cases"=>rows,"scope"=>"48 mixed harmonic cases; global storage, not elementwise conservation; no PML"))
