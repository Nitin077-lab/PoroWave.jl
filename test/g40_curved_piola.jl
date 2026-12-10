include("common.jl")
records=Any[]
@testset "M1.H03 curved Piola geometry and topology" begin
    m=Biot(G=2.,nu=.25,n=.3,rho_s=2.,rho_f=1.,alpha=.8,M=4.,kD=.1,g=1.)
    mesh=P.polar_mesh(;radii=[1.,1.2,1.4],Nth=8,mats=[1,1])
    dm=P.curved_conservative_dofs(mesh,[m]);z=ComplexF64[sin(j)+im*cos(2j) for j in 1:dm.n]
    max_divergence_defect=0.;max_point_trace_jump=0.
    gx,gw=P.gauss1d(7)
    for e in axes(mesh.E,2)
        X=mesh.X[:,mesh.E[:,e]];coeff=vcat(dm.signs[:,e].*z[dm.F[:,e]],z[dm.interior[:,e]])
        volume=0im;edge=0im
        for (xi,eta,w) in P.gauss2d(7)
            R,divR,_,_,dj=P.rt1_values(X,xi,eta);volume+=sum(divR.*coeff)*dj*w
            @test all(isfinite,R)
        end
        for j in 1:4,(s,w) in zip(gx,gw)
            xi,eta=j==1 ? (s,-1.) : j==2 ? (1.,s) : j==3 ? (s,1.) : (-1.,s)
            R,_,_,dN,_=P.rt1_values(X,xi,eta);t=X*dN[j in (1,3) ? 1 : 2,:]
            normal=j in (1,2) ? [t[2],-t[1]] : [-t[2],t[1]]
            edge+=sum((R*coeff).*normal)*w
        end
        max_divergence_defect=max(max_divergence_defect,abs(volume-edge))
    end
    for os in dm.owners
        length(os)==2 || continue
        a,b=os
        for s in gx
            traces=ComplexF64[];positions=Vector{Float64}[]
            # Map the neighbor's edge coordinate from its physical endpoint ordering.
            ea,ja=a;eb,jb=b;aa,ba=P.RT_EDGE_PARAMETER_ENDS[ja];ab,bb=P.RT_EDGE_PARAMETER_ENDS[jb]
            same=mesh.E[aa,ea]==mesh.E[ab,eb]
            for (index,(e,j)) in enumerate((a,b))
                q=index==1 || same ? s : -s
                xi,eta=j==1 ? (q,-1.) : j==2 ? (1.,q) : j==3 ? (q,1.) : (-1.,q)
                X=mesh.X[:,mesh.E[:,e]];f=P.curved_conservative_fields(mesh,dm,z,[m],e,xi,eta)
                _,dN=P.shape_q9(xi,eta);t=X*dN[j in (1,3) ? 1 : 2,:]
                n=j in (1,2) ? [t[2],-t[1]] : [-t[2],t[1]]
                push!(traces,sum(f.r.*n));push!(positions,f.position)
            end
            @test norm(positions[1]-positions[2])<1e-13
            max_point_trace_jump=max(max_point_trace_jump,abs(sum(traces)))
        end
    end
    @test max_divergence_defect<1e-12
    @test max_point_trace_jump<1e-12
    # Independently differentiate the physical vector interpolation, not its analytic divergence.
    derivative_errors=Float64[];step=1e-5
    for e in (1,7,12)
        X=mesh.X[:,mesh.E[:,e]];coeff=vcat(dm.signs[:,e].*z[dm.F[:,e]],z[dm.interior[:,e]])
        xi,eta=.231,-.417
        vector(a,b)=first(P.rt1_values(X,a,b))*coeff
        physical_gradient=hcat((vector(xi+step,eta)-vector(xi-step,eta))/(2step),
                               (vector(xi,eta+step)-vector(xi,eta-step))/(2step))
        _,dN=P.shape_q9(xi,eta);physical_gradient/=X*transpose(dN)
        _,divR,_,_,_=P.rt1_values(X,xi,eta)
        exact=sum(divR.*coeff)
        push!(derivative_errors,abs(tr(physical_gradient)-exact)/max(abs(exact),1.))
    end
    @test maximum(derivative_errors)<1e-7
    # Positive local 90-degree rotations exercise reversed edge parameterization.
    E=copy(mesh.E);rotation=[2,3,4,1,6,7,8,5,9]
    for e in 2:2:size(E,2);E[:,e]=E[rotation,e];end
    rotated=P.Mesh(copy(mesh.X),E,copy(mesh.mat),copy(mesh.region),deepcopy(mesh.sets),deepcopy(mesh.info))
    rd=P.curved_conservative_dofs(rotated,[m]);rz=ComplexF64[sin(j)+im*cos(2j) for j in 1:rd.n]
    reversed_faces=0;rotated_jump=0.
    for os in rd.owners
        length(os)==2 || continue
        (ea,ja),(eb,jb)=os;aa,_=P.RT_EDGE_PARAMETER_ENDS[ja];ab,_=P.RT_EDGE_PARAMETER_ENDS[jb]
        same=rotated.E[aa,ea]==rotated.E[ab,eb];reversed_faces+=!same
        for s in gx
            traces=ComplexF64[];positions=Vector{Float64}[]
            for (index,(e,j)) in enumerate(os)
                q=index==1 || same ? s : -s
                xi,eta=j==1 ? (q,-1.) : j==2 ? (1.,q) : j==3 ? (q,1.) : (-1.,q)
                X=rotated.X[:,rotated.E[:,e]];v=P.curved_conservative_fields(rotated,rd,rz,[m],e,xi,eta)
                _,dN=P.shape_q9(xi,eta);t=X*dN[j in (1,3) ? 1 : 2,:]
                n=j in (1,2) ? [t[2],-t[1]] : [-t[2],t[1]]
                push!(traces,sum(v.r.*n));push!(positions,v.position)
            end
            @test norm(positions[1]-positions[2])<1e-13
            rotated_jump=max(rotated_jump,abs(sum(traces)))
        end
    end
    @test reversed_faces>0 && rotated_jump<1e-12
    # On straight cells this generalized implementation must reproduce the existing branch.
    straight=P.rect_mesh(0.,1.,0.,1.,2,2)
    old=P.conservative_rt1_dofs(straight);new=P.curved_conservative_dofs(straight,[m])
    # Numbering differs; compare matrices after matching physical face/interior/pressure slots.
    perm=zeros(Int,new.n);perm[vec(old.U)]=vec(new.U)
    for e in axes(straight.E,2)
        perm[old.F[:,e]]=new.F[:,e];perm[old.interior[:,e]]=new.interior[:,e];perm[old.P[:,e]]=new.P[:,e]
    end
    @test sort(perm)==collect(1:new.n)
    A=P.conservative_matrix(straight,old,[m],.7;ps=2.,nq=5)
    C=P.curved_conservative_matrix(straight,new,[m],.7;ps=2.,nq=5)
    relative_matrix_difference=norm(A-C[perm,perm])/norm(A)
    @test relative_matrix_difference<1e-14
    # A bonded elastic layer has only shared solid DOFs, never artificial fluid/pressure DOFs.
    mesh.mat[1:8].=2;lined=P.curved_conservative_dofs(mesh,[m,Elastic(E=10.,nu=.2,rho=2.)])
    @test all(iszero,lined.F[:,1:8]) && all(iszero,lined.P[:,1:8])
    # Bonded face midpoint mismatches and inadmissible materials must be rejected.
    badE=copy(mesh.E);badE[8,9]=badE[9,9]
    bad=P.Mesh(copy(mesh.X),badE,copy(mesh.mat),copy(mesh.region),deepcopy(mesh.sets),deepcopy(mesh.info))
    @test_throws ErrorException P.curved_conservative_dofs(bad,[m,Elastic(E=10.,nu=.2,rho=2.)])
    @test_throws ArgumentError Biot(G=2.,nu=.6,n=.3,rho_s=2.,rho_f=1.,alpha=.8,M=4.,kD=.1,g=1.)
    save_result("g40_curved_piola",Dict("max_divergence_theorem_defect"=>max_divergence_defect,
        "max_point_normal_trace_jump"=>max_point_trace_jump,"straight_matrix_relative_difference"=>relative_matrix_difference,
        "independent_physical_divergence_relative_errors"=>derivative_errors,
        "reversed_parameter_faces"=>reversed_faces,"rotated_point_normal_trace_jump"=>rotated_jump,
        "scope"=>"Isoparametric Piola identities, orientation, straight-branch consistency and soil-only fluid topology. Not a uniform stability or field accuracy proof."))
end
