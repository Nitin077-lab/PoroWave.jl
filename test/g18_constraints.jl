include(joinpath(@__DIR__,"common.jl"))
@testset "G18 simultaneous constraints and compensated residual" begin
    dm = P.DofMap(reshape([1,2],2,1),reshape([3,4],2,1),[0],4)
    for normal in ((0.,1.),(1.,0.),(3.,4.)), fixed in (1,2,3,4)
        c=P.Constraints(); P.fix!(c,fixed,0.2+0.3im); P.seal!(c,1,normal...)
        T,g=P.transformation(dm,c); row=[-normal[1],-normal[2],normal[1],normal[2]]
        @test size(T,2)==2
        @test norm(transpose(row)*T)<1e-13
        @test abs(sum(row.*g))<1e-13
        @test g[fixed]≈0.2+0.3im
    end
    c=P.Constraints(); P.seal!(c,1,1,0); P.seal!(c,1,0,1); P.seal!(c,1,2,0)
    T,g=P.transformation(dm,c); @test size(T,2)==2
    @test norm(T[1:2,:]-T[3:4,:])<1e-13
    c=P.Constraints(); P.fix!(c,1,1); P.fix!(c,3,2); P.seal!(c,1,1,0)
    @test_throws ErrorException P.transformation(dm,c)
    @test_throws ArgumentError P.fix!(c,1,2)
    c=P.Constraints(); P.mpc!(c,1,[(2,2.)]); P.mpc!(c,2,[(3,3.)]); P.fix!(c,3,2)
    T,g=P.transformation(dm,c); @test g[1:3]≈[12,6,2]; @test size(T,2)==1
    c=P.Constraints(); P.mpc!(c,1,[(2,1.)]); P.mpc!(c,2,[(1,1.)])
    T,g=P.transformation(dm,c); @test size(T,2)==3
    dms=P.DofMap([1 3;2 4],zeros(Int,2,2),[0,0],4)
    c=P.Constraints(); P.fix!(c,1); P.slip!(c,1,2,3,4)
    T,g=P.transformation(dms,c); @test size(T,2)==2
    @test norm(transpose([3.,4.,-3.,-4.])*T)<1e-13
    # Large cancellation: standard Float64 matvec may lose the unit residual.
    A=sparse(ComplexF64[1e16 1 -1e16; 0 2 1; 1 0 3]); y=ones(ComplexF64,3); b=zeros(ComplexF64,3)
    reference=ComplexF64.(Complex{BigFloat}.(b)-Complex{BigFloat}.(Matrix(A))*Complex{BigFloat}.(y))
    @test P.accurate_residual(A,y,b) == reference
    T=sparse(1:3,1:3,ones(3)); diag=Dict{String,Any}()
    x,_=P.solve_constrained(A,ComplexF64[1,2,3],T,zeros(ComplexF64,3);refine=4,diagnostics=diag)
    @test diag["backward_error"]<=diag["initial_backward_error"]
    save_result("g18_constraints",Dict("status"=>"PASS","solve_diagnostics"=>diag))
end
