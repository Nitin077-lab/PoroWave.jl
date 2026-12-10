include("common.jl")
include("closed_form_runs.jl")
records=Any[]
# Independent continuum state equation, no FE or Biot modal helper.
# State = [solid U_y, total sigma_yy, pore p, relative fluid displacement r_y].
function layer_generator(m,w)
    H=P.lame(m)+2m.G
    ComplexF64[0 1/H m.alpha/H 0;
      -w^2*P.density(m) 0 0 -w^2*m.rho_f;
      w^2*m.rho_f 0 0 w^2*m.tau*m.rho_f/m.n+im*w*m.rho_f*m.g/m.kD;
      0 -m.alpha/H -m.alpha^2/H-m.invM 0]
end
@testset "G27 permeable layered-soil transmission" begin
    mats=[Biot(G=2.,nu=.25,n=.25,rho_s=2.,rho_f=1.,alpha=.7,M=5.,kD=.1,g=1.,tau=1.2),
          Biot(G=6.,nu=.3,n=.45,rho_s=2.5,rho_f=1.,alpha=.9,M=8.,kD=.01,g=1.,tau=1.8)]
    w=.5;ub=1e-6;ps=2.;Q=layer_generator.(mats,w);prop=exp(.5Q[2])*exp(.5Q[1])
    for top in (:drained,:sealed)
        rows=Any[];bc=[2,top==:drained ? 3 : 4]
        base=ComplexF64[ub,0,0,0];base[[2,3]]=-(prop[bc,[2,3]]\(prop[bc,:]*base))
        exact(y)= y<=-.5 ? exp((y+1)*Q[1])*base : exp((y+.5)*Q[2])*exp(.5Q[1])*base
        refpeak=[maximum(abs(exact(y)[j]) for y in range(-1.,0.;length=801)) for j in 1:4]
        for ny in (8,16,32,64)
            lines=collect(range(-1.,0.;length=ny+1));mesh=column_mesh(lines)
            mesh.mat[ny÷2+1:end].=2
            dm=P.conservative_rt1_dofs(mesh);c=P.Constraints()
            for k in axes(mesh.X,2);P.fix!(c,dm.U[1,k]);end
            for k in mesh.sets[:base];P.fix!(c,dm.U[2,k],ub);end
            for owners in dm.owners
                length(owners)==1 || continue
                e,j=only(owners); j==3 && top==:drained && continue
                for d in dm.F[2j-1:2j,e];P.fix!(c,d);end
            end
            A=P.conservative_matrix(mesh,dm,mats,w;ps);T,g=P.conservative_transformation(dm,c)
            z,_=P.solve_constrained(A,zeros(ComplexF64,dm.n),T,g;refine=3)
            errors=zeros(4)
            for e in 1:ny,(xi,eta,_) in P.gauss2d(5)
                f=P.conservative_fields(mesh,dm,z,e,xi,eta;ps);m=mats[mesh.mat[e]]
                sig=P.lame(m)*tr(f.gU)+2m.G*f.gU[2,2]-m.alpha*f.p
                errors=max.(errors,abs.([f.U[2],sig,f.p,f.r[2]]-exact(f.position[2])))
            end
            lo=P.conservative_fields(mesh,dm,z,ny÷2,0.,1.;ps)
            hi=P.conservative_fields(mesh,dm,z,ny÷2+1,0.,-1.;ps)
            a=P.conservative_audit(mesh,dm,z,mats,w;ps)
            @test maximum(abs,a.defect)<1e-17
            @test abs(lo.r[2]-hi.r[2])<1e-18
            @test abs(lo.U[2]-hi.U[2])<1e-18
            row=(;ny,peak_errors=errors./refpeak,closure=a.closure,pressure_jump_relative=abs(lo.p-hi.p)/refpeak[3],
                absolute_W_jump=abs(lo.U[2]+lo.r[2]/mats[1].n-hi.U[2]-hi.r[2]/mats[2].n))
            push!(rows,row);println(top," layered ",row)
        end
        @test all(rows[end].peak_errors .< rows[1].peak_errors/12)
        @test maximum(rows[end].peak_errors)<.001
        @test rows[end].pressure_jump_relative<rows[1].pressure_jump_relative/10
        # Different porosity means W need not be continuous even though r.n is.
        @test rows[end].absolute_W_jump>1e-12
        push!(records,(;top,rows))
    end
end
save_result("g27_conservative_layers",Dict("cases"=>records,"scope"=>"Two permeably bonded saturated layers with distinct porosity, permeability, compressibility, stiffness and tortuosity. Independent four-state continuum matrix exponential reference. Not a curved soil/liner or imperfect-interface benchmark."))
