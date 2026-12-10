include("common.jl")
records=Any[]
@testset "G25 RT1 two-dimensional boundary mechanics" begin
    # Nonzero natural pressure, coupled two-dimensional polynomial loading,
    # bilinear distorted geometry, and rotated local numbering. No FE matrix
    # is used to manufacture the external force.
    for rotated in (false,true)
        mesh=P.rect_mesh(0.,1.,0.,1.,3,2)
        for k in unique(vec(mesh.E[1:4,:]))
            x,y=mesh.X[:,k];mesh.X[:,k]=[x+.07sinpi(x)*sinpi(y),y+.04sinpi(x)*sinpi(y)]
        end
        for e in axes(mesh.E,2)
            nd=mesh.E[:,e]
            for (j,(a,b)) in enumerate(P.RT_EDGES);mesh.X[:,nd[j+4]]=(mesh.X[:,nd[a]]+mesh.X[:,nd[b]])/2;end
            mesh.X[:,nd[9]]=sum(mesh.X[:,nd[1:4]];dims=2)[:]/4
        end
        if rotated
            # Rotate alternating elements 90 degrees without changing geometry.
            for e in 1:2:size(mesh.E,2);mesh.E[:,e]=mesh.E[[2,3,4,1,6,7,8,5,9],e];end
        end
        m=Biot(G=2.,nu=.25,n=.3,rho_s=2.,rho_f=1.,alpha=.8,M=5.,kD=.1,g=1.,tau=1.4)
        dm=P.conservative_rt1_dofs(mesh);omega=1.3;ps=2.;c=P.Constraints();rhs=zeros(ComplexF64,dm.n)
        aa=.02;bb=.03;cc=.04
        ufun(x,y)=ComplexF64[aa*x+bb*x*x/2+cc*x*y,0.]
        pfun(x,y)=-m.alpha*(aa+bb*x+cc*y)/m.invM
        gradp=-m.alpha/m.invM*[bb,cc];rf=ComplexF64[.01,-.02]
        divsigma=[(P.lame(m)+2m.G)*bb-m.alpha*gradp[1],(P.lame(m)+m.G)*cc-m.alpha*gradp[2]]
        for k in unique(vcat(values(mesh.sets)...)),j in 1:2;P.fix!(c,dm.U[j,k],ufun(mesh.X[:,k]...)[j]);end
        for owners in dm.owners
            length(owners)==1 || continue
            e,j=only(owners);X=mesh.X[:,mesh.E[:,e]]
            for (k,s) in enumerate((-1/sqrt(3),1/sqrt(3)))
                xi,eta=j==1 ? (s,-1.) : j==2 ? (1.,s) : j==3 ? (s,1.) : (-1.,s)
                N,dN=P.shape_q9(xi,eta);pos=X*N;t=X*dN[j in (1,3) ? 1 : 2,:]
                normal=j in (1,2) ? [t[2],-t[1]] : [-t[2],t[1]]
                if pos[1]<1e-10 || pos[2]<1e-10
                    P.fix!(c,dm.F[2j-2+k,e],sum(rf.*normal))
                else
                    # Pressure is a NATURAL fluid datum: -integral p v_r.n.
                    rhs[dm.F[2j-2+k,e]]-=pfun(pos...)
                end
            end
        end
        for e in axes(mesh.E,2)
            nd=mesh.E[:,e];X=mesh.X[:,nd];ds=vcat(dm.F[:,e],dm.interior[:,e]);signs=vcat(dm.signs[:,e],ones(4))
            for (xi,eta,w) in P.gauss2d(6)
                R,_,N,_,dj=P.rt1_values(X,xi,eta);u=ufun((X*N)...)
                fu=-divsigma-omega^2*(P.density(m)*u+m.rho_f*rf)
                fr=gradp-omega^2*m.rho_f*u-(omega^2*m.tau*m.rho_f/m.n+im*omega*m.rho_f*m.g/m.kD)*rf
                for a in 1:9,j in 1:2;rhs[dm.U[j,nd[a]]]+=fu[j]*N[a]*w*dj;end
                rhs[ds]+=transpose(R)*fr.*signs*w*dj
            end
        end
        A=P.conservative_matrix(mesh,dm,[m],omega;ps,nq=6);T,g=P.conservative_transformation(dm,c)
        z,_=P.solve_constrained(A,rhs,T,g;refine=3);eu=er=ep=0.
        for e in axes(mesh.E,2),(xi,eta,_) in P.gauss2d(5)
            f=P.conservative_fields(mesh,dm,z,e,xi,eta;ps)
            eu=max(eu,norm(f.U-ufun(f.position...)));er=max(er,norm(f.r-rf));ep=max(ep,abs(f.p-pfun(f.position...)))
        end
        a=P.conservative_audit(mesh,dm,z,[m],omega;ps,nq=6)
        @test eu<1e-10
        @test er<1e-10
        @test ep<1e-9
        @test maximum(abs,a.defect)<1e-13
        @test a.face_jump<1e-15
        @test norm(A-transpose(A))/norm(A)<1e-14
        push!(records,(;rotated,U_error=eu,r_error=er,p_error=ep,face_jump=a.face_jump,max_cell_defect=maximum(abs,a.defect)))
    end
end
save_result("g25_conservative_boundary",Dict("cases"=>records,"scope"=>"2D distorted bilinear, nonzero natural pressure, polynomial exact field and rotated local edge orientations; no global stability theorem."))
