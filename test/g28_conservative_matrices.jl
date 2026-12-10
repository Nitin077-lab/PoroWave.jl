include("common.jl")
include("conservative_transient_runs.jl")
rows=Any[]
@testset "G28 real conservative matrices and DAE initialization" begin
    for order in (0,1), invM in (0.,.2), kd in (.1,Inf)
        f=transient_fixture(;invM,kD=kd,order);K,C,M=f.K,f.C,f.M;s=f.sys
        for w in (.3,2.,17.)
            H=P.conservative_matrix(f.mesh,f.dm,[f.m],w;ps=2.)
            mismatch=norm(K-w^2*M-im*w*C-H)/norm(H)
            @test mismatch<1e-13
        end
        @test norm(K-transpose(K))<1e-12
        @test eigmin(Symmetric(Matrix(s.M[s.q,s.q])))>0
        @test eigmin(Symmetric(Matrix(s.C[s.q,s.q]))) > -1e-10
        load=zeros(size(K,1));load[f.dm.U[1,f.mesh.sets[:right]]].=.01
        reduced=transpose(s.T)*load
        ini=P.conservative_initial(s,zeros(length(s.q)),zeros(length(s.q)),reduced)
        ar=zeros(size(s.K,1));ar[s.q]=ini.a
        @test norm(s.M*ar+s.K*ini.x-reduced)<1e-10
        @test norm(s.B*ini.x[s.q]-s.S*ini.x[s.p])<1e-12
        if invM==0
            q=ones(length(s.q))
            @test_throws ArgumentError P.conservative_initial(s,q,zero(q),reduced)
            @test_throws ArgumentError P.conservative_initial(s,zero(q),q,reduced)
        end
        push!(rows,(;order,invM,kD=kd,initial_pressure_norm=norm(ini.x[s.p]),initial_acceleration_norm=norm(ini.a)))
    end
    f=transient_fixture()
    for method in (P.integrate_conservative,P.integrate_conservative_sdirk)
        @test_throws ArgumentError method(f.K,f.C,f.M,f.T;dt=-.1,nsteps=1)
        @test_throws ArgumentError method(f.K,f.C,f.M,f.T;force=t->fill(NaN,size(f.K,1)),dt=.1,nsteps=1)
        source=zeros(size(f.K,1));source[first(f.dm.P)]=1.
        @test_throws ErrorException method(f.K,f.C,f.M,f.T;force=t->source,dt=.1,nsteps=1)
    end
end
save_result("g28_conservative_matrices",Dict("cases"=>rows,"scope"=>"Independent real K/C/M versus harmonic assembly; mixed DAE initialization with zero fluid source and stationary homogeneous essential conditions."))
