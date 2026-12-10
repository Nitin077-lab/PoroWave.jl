# Check G39: exact nodal coordinate change between the absolute and relative unknowns.
# Checks an exact nodal coordinate change of the SAME Q9/Q1 space.
# Passing does not establish continuum accuracy, stability or conservation.
include("common.jl")
include("annulus_hydraulic_runs.jl")

function relative_transform_geometry(kind)
    mesh = if kind == :straight
        P.rect_mesh(0., 1., 0., 1., 1, 1)
    elseif kind == :distorted
        P.rect_mesh(0., 1., 0., 1., 1, 1;
            distort=(x,y)->(x+.12sin(pi*x)*sin(pi*y),y+.07sin(pi*x)*sin(pi*y)))
    elseif kind == :curved
        P.polar_mesh(;radii=[2.,2.05],Nth=8,mats=[1])
    else
        error("Unknown geometry")
    end
    # Keep a single element, retaining its actual geometric map and local node order.
    X=copy(mesh.X[:,mesh.E[:,1]])
    P.Mesh(X,reshape(collect(1:9),9,1),[1],[:interior],
        Dict{Symbol,Vector{Int}}(),Dict{Symbol,Any}(:geometry=>kind))
end

function transformation_block_errors(reference,candidate)
    difference=candidate-reference
    scale=maximum(abs,reference;init=0.)
    normscale=norm(reference)
    # Absolute errors are coefficient errors in this explicitly scaled pressure
    # basis. Compare normalized errors within a block, not between physical units.
    (;absolute_maximum=maximum(abs,difference;init=0.),absolute_frobenius=norm(difference),
        reference_maximum=scale,reference_frobenius=normscale,
        scaled_maximum=scale==0 ? (iszero(norm(difference)) ? 0. : Inf) : maximum(abs,difference)/scale,
        scaled_frobenius=normscale==0 ? (iszero(norm(difference)) ? 0. : Inf) : norm(difference)/normscale)
end

records=Any[]
save_result("continuous_relative_transform_v1",(;status="started",cases=records,
    scope="Algebra only; independent direct assembly compared with exact congruence of the same FE spaces."))
@testset "Exact continuous Q9/Q1 U-W to U-r coordinate change" begin
    for family in (:production,:dimensionless),tau in (1.,1.7),geometry in (:straight,:distorted,:curved),nq in (3,5)
        m=family==:production ? production_material(;tau) :
            Biot(G=2.,nu=.25,n=.3,rho_s=2.,rho_f=1.,alpha=.8,invM=.2,kD=.1,g=1.,tau=tau)
        mesh=relative_transform_geometry(geometry);dm=P.build_dofs(mesh,Any[m])
        w=family==:production ? 2pi : 1.3
        ps=m.G;X=mesh.X;nd=18;ip=37:40
        absolute=P.biot_matrix(X,m,w;nq,ps)
        direct_global=hydraulic_relative_matrix(mesh,dm,Any[m],w;ps,nq)
        local_dofs=P.elemdofs(dm,collect(1:9),m)
        direct=Matrix(direct_global[local_dofs,local_dofs])
        # [U,W,p] = L*[U,r,p], W=U+r/n; same scaled p in both.
        L=zeros(40,40);L[1:nd,1:nd]=Matrix{Float64}(I,nd,nd)
        L[nd+1:2nd,1:nd]=Matrix{Float64}(I,nd,nd)
        L[nd+1:2nd,nd+1:2nd]=Matrix{Float64}(I,nd,nd)/m.n
        L[ip,ip]=Matrix{Float64}(I,4,4)
        transformed=transpose(L)*absolute*L
        blocks=Dict("U"=>1:nd,"r"=>nd+1:2nd,"scaled_pressure"=>ip)
        errors=Dict{String,Any}()
        for (an,ar) in blocks,(bn,br) in blocks
            stat=transformation_block_errors(transformed[ar,br],direct[ar,br])
            errors[an*"_"*bn]=stat
        end
        overall=transformation_block_errors(transformed,direct)
        row=(;family,tau,geometry,nq,omega=w,pressure_scale=ps,
            material=(;G=m.G,nu=m.nu,n=m.n,rho_s=m.rho_s,rho_f=m.rho_f,alpha=m.alpha,
                invM=m.invM,kD=m.kD,g=m.g,tau=m.tau),overall,blocks=errors)
        push!(records,row)
        save_result("continuous_relative_transform_v1",(;status="in progress",cases=records,
            scope="Same Q9/Q1 spaces and geometry. Transpose congruence (not adjoint) for complex-symmetric harmonic weak form. No solves or field-accuracy assertion."))
        println("family=",family," tau=",tau," geometry=",geometry," nq=",nq," scaled matrix error=",overall.scaled_frobenius);flush(stdout)
        @test overall.scaled_frobenius < 2e-12
        @test maximum(v.scaled_frobenius for v in values(errors)) < 2e-11
    end
end
save_result("continuous_relative_transform_v1",(;status="PASS",cases=records,
    scope="24 element comparisons, physical/dimensionless tau1/1.7, straight/distorted/curved maps,3/5point quadrature. Only algebraic equivalence of the unchanged FE space; no continuum, inf-sup, interface or production acceptance."))
