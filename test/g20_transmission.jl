include(joinpath(@__DIR__,"common.jl"))
include(joinpath(@__DIR__,"mms_defs.jl"))
# Bonded saturated layer x<1 and elastic support 1<x<2. Interface U is UNKNOWN.
# Constant total compression S, sealed relative normal flow; exact affine fields.
# Harmonic body forces balance inertia, leaving exactly continuous total traction.
rows=[]
@testset "G20 unknown soil-support interface: compression, traction and sealing" begin
    for contrast in (10.,1000.), invM in (0.1,1.), nel in (2,4,8)
        mesh=rect_mesh(0.,2.,0.,1.,2nel,nel)
        for e in axes(mesh.E,2)
            mesh.mat[e]=sum(mesh.X[1,mesh.E[:,e]])/9 <1 ? 1 : 2
        end
        soil=Biot(G=1.,nu=.3,n=.3,rho_s=2.,rho_f=1.,alpha=.8,invM=invM,kD=.05,g=1.,tau=1.7)
        liner=Elastic(G=contrast,nu=.2,rho=2.5); mats=Any[soil,liner]
        S=-.01; w=.7; ps=1.3
        es=S/(P.lame(soil)+2soil.G+soil.alpha^2/invM)
        el=S/(P.lame(liner)+2liner.G); pressure=-soil.alpha*es/invM
        U(xx)=[xx<=1 ? es*xx : es+el*(xx-1),0.]
        dm=P.build_dofs(mesh,mats); A=P.assemble(mesh,dm,mats,w;ps=ps); f=zeros(ComplexF64,dm.n)
        for e in axes(mesh.E,2)
            nodes=mesh.E[:,e]; X=mesh.X[:,nodes]; m=mats[mesh.mat[e]]; d=P.elemdofs(dm,nodes,m)
            if m isa Biot
                fs(x,y)=-w^2*(P.mss(m)+P.msf(m))*U(x)
                ff(x,y)=-w^2*(P.mff(m)+P.msf(m))*U(x)
                f[d].+=P.biot_load(X,m,fs,ff,(x,y)->0.;ps=ps,nq=4)
            else
                f[d].+=elastic_load(X,(x,y)->-w^2*m.rho*U(x);nq=4)
            end
        end
        # Applied outer support traction, no interface load or prescribed interface U.
        xg,wg=P.gauss1d(4)
        for e in axes(mesh.E,2)
            nodes=mesh.E[:,e]; X=mesh.X[:,nodes]
            all(abs.(X[1,[2,3,6]].-2).<1e-12) || continue
            for (eta,wt) in zip(xg,wg)
                N,dN=P.shape_q9(1.,eta); ds=norm(X*dN[2,:])*wt
                for (a,k) in enumerate(nodes); f[dm.U[1,k]]+=N[a]*S*ds; end
            end
        end
        c=P.Constraints()
        for k in mesh.sets[:left]; P.fix!(c,dm.U[1,k]); P.seal!(c,k,1,0); end
        for k in union(mesh.sets[:bottom],mesh.sets[:top])
            P.fix!(c,dm.U[2,k]); dm.W[2,k]>0 && P.fix!(c,dm.W[2,k])
        end
        iface=findall(abs.(mesh.X[1,:].-1).<1e-12)
        for k in iface; P.seal!(c,k,1,0); end
        @test all(!haskey(c.fixed,dm.U[1,k]) for k in iface)
        T,g=P.transformation(dm,c); x,_=P.solve_constrained(A,f,T,g;refine=3)
        eu=ep=et=0.
        for e in axes(mesh.E,2)
            m=mats[mesh.mat[e]]; X=mesh.X[:,mesh.E[:,e]]; ue=x[P.elemdofs(dm,mesh.E[:,e],m)]
            for (xi,eta,_) in P.gauss2d(3)
                fh=P.point_fields(X,m,ue,xi,eta;ps=ps)
                eu=max(eu,norm(fh.U-U(fh.x))/abs(es)); et=max(et,abs(fh.st[1]-S)/abs(S))
                m isa Biot && (ep=max(ep,abs(fh.p-pressure)/abs(pressure)))
            end
        end
        sealerr=maximum(abs(x[dm.W[1,k]]-x[dm.U[1,k]]) for k in iface)/abs(es)
        @test eu<1e-8 && ep<1e-8 && et<1e-8 && sealerr<1e-12
        push!(rows,(;contrast,invM,nel,displacement=eu,pore_pressure=ep,total_traction=et,sealing=sealerr))
    end
end
save_result("g20_transmission",Dict("cases"=>rows,"scope"=>"affine bonded sealed transmission; unknown interface; not curved/slip/local-flux validation"))
