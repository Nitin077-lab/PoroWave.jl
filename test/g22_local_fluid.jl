# Raw flux conservation, independently integrated faces/volume; no flux recovery.
include("common.jl")
include("closed_form_runs.jl")
records=Any[]
@testset "G22 local fluid balance" begin
    # Polynomial field on a distorted mesh tests curved-edge orientation and
    # divergence theorem without relying on a finite-element solve.
    m=Biot(G=2.0,nu=0.25,n=0.3,rho_s=2.0,rho_f=1.0,alpha=0.8,M=5.0,kD=0.1,g=1.0,tau=1.4)
    mesh=P.rect_mesh(0.,1.,0.,1.,3,3;distort=(x,y)->(x+0.05sinpi(x)*sinpi(y),y+0.03sinpi(x)*sinpi(y)))
    dm=P.build_dofs(mesh,Any[m]); z=zeros(ComplexF64,dm.n)
    for k in axes(mesh.X,2)
        xx,yy=mesh.X[:,k]
        z[dm.U[:,k]]=[xx+2yy,3xx-yy]
        z[dm.W[:,k]]=[xx^2+yy,yy^2-xx]
        dm.P[k]>0 && (z[dm.P[k]]=2)
    end
    b=P.local_fluid_balance(mesh,dm,Any[m],z;patches=[collect(1:9)])
    @test b.divergence_theorem_defect < 1e-12
    # div U=0; integral p/M=0.4, integral n div W=0.6 on unit square.
    @test abs(sum(b.storage)-0.4)<1e-12
    @test abs(sum(b.outward)-0.6)<1e-12
    @test abs(b.global_defect-1)<1e-12
    for top in (:drained,:sealed)
        rows=Any[]
        for ny in (16,32,64,128)
            mesh=column_mesh(collect(range(-1.,0.;length=ny+1));w=0.2)
            dm=P.build_dofs(mesh,Any[m]); c=P.Constraints()
            for k in axes(mesh.X,2)
                P.fix!(c,dm.U[1,k]); P.fix!(c,dm.W[1,k])
            end
            for k in mesh.sets[:base]
                P.fix!(c,dm.U[2,k],1e-6); P.fix!(c,dm.W[2,k],1e-6)
            end
            for k in mesh.sets[:top]
                top==:drained ? P.fix!(c,dm.P[k]) : P.mpc!(c,dm.W[2,k],[(dm.U[2,k],1.0)])
            end
            omega=1.; A=P.assemble(mesh,dm,Any[m],omega;ps=m.G)
            T,g=P.transformation(dm,c); x,_=P.solve_constrained(A,zeros(ComplexF64,dm.n),T,g)
            b=P.local_fluid_balance(mesh,dm,Any[m],x;ps=m.G,patches=[collect(j:j+1) for j in 1:2:ny])
            ex=P.column_solution(m,omega,1.;ub=1e-6+0im,top=top)
            pp=maximum(abs(ex(y)[3]) for y in range(-1.,0.;length=4001))
            qp=maximum(abs(-im*omega*m.n*(ex(y)[2]-ex(y)[1])) for y in range(-1.,0.;length=4001))
            ep=eq=0.
            for k in axes(mesh.X,2)
                e=ex(mesh.X[2,k]); q=-im*omega*m.n*(x[dm.W[2,k]]-x[dm.U[2,k]])
                eq=max(eq,abs(q-(-im*omega*m.n*(e[2]-e[1]))))
                dm.P[k]>0 && (ep=max(ep,abs(m.G*x[dm.P[k]]-e[3])))
            end
            scale=sum(abs.(b.storage))+sum(abs.(b.outward))
            closure=sum(abs.(b.defect))/scale
            patchclosure=sum(abs(p.defect) for p in b.patches)/scale
            # The internal horizontal faces must cancel independently of solve.
            cancellation=maximum(abs(b.faces[3,j]+b.faces[1,j+1]) for j in 1:ny-1)
            @test b.divergence_theorem_defect < 1e-17
            @test cancellation < 1e-17
            @test all(isfinite,b.defect)
            push!(rows,(;ny,pressure_peak_relative=ep/pp,discharge_peak_relative=eq/qp,
                element_closure=closure,paired_patch_closure=patchclosure,
                global_defect_abs=abs(b.global_defect),max_element_defect=maximum(abs.(b.defect)),
                max_internal_face_jump=cancellation,divergence_identity=b.divergence_theorem_defect))
        end
        @test rows[end].pressure_peak_relative < rows[1].pressure_peak_relative/8
        @test rows[end].discharge_peak_relative < rows[1].discharge_peak_relative/4
        @test rows[end].element_closure < rows[1].element_closure/4
        push!(records,(;top,rows))
    end
end
save_result("g22_local_fluid",Dict("cases"=>records,
    "scope"=>"Dimensionless homogeneous dynamic Biot columns, raw flux. Relative closure uses sum of absolute storage and outward terms on each mesh; reference field errors use fixed analytic peaks. Not exact local conservation or an a posteriori bound."))
