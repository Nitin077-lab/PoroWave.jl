function curved_hydraulic_fixture(nt,h;kwargs...)
    f=hydraulic_fixture(nt,h,:relative;kwargs...)
    dm=P.curved_conservative_dofs(f.mesh,f.mats)
    merge(f,(;dm,variables=:conservative))
end

function curved_hydraulic_solve(f,reference;nq=5)
    c=P.Constraints();m,mesh,dm=f.m,f.mesh,f.dm;o=reference.refs["8.000000000000"]
    for k in mesh.sets[:outer]
        dir=mesh.X[:,k]/norm(mesh.X[:,k])
        for a in 1:2;P.fix!(c,dm.U[a,k],o.total[1]*dir[a]);end
    end
    projection_checks=Any[]
    for os in dm.owners
        length(os)==1 || continue
        e,j=only(os);nd=mesh.E[:,e];X=mesh.X[:,nd]
        outer=all(k->k in mesh.sets[:outer],nd[collect(P.RT_EDGES[j])])
        values=zeros(ComplexF64,2)
        if outer
            function project(nq)
                mass=zeros(2,2);rhs=zeros(ComplexF64,2)
                gx,gw=P.gauss1d(nq)
                for (s,w) in zip(gx,gw)
                    xi,eta=j==1 ? (s,-1.) : j==2 ? (1.,s) : j==3 ? (s,1.) : (-1.,s)
                    N,dN=P.shape_q9(xi,eta);pos=[sum(N[k]*X[a,k] for k in eachindex(N)) for a in 1:2]
                    t=X*dN[j in (1,3) ? 1 : 2,:];normal=j in (1,2) ? [t[2],-t[1]] : [-t[2],t[1]]
                    radius=hypot(pos...);r=reference.refs[@sprintf("%.12f",radius)].relative
                    fluxdensity=r*sum(pos/radius.*normal);L=[(1-sqrt(3)*s)/2,(1+sqrt(3)*s)/2]
                    mass+=L*transpose(L)*w;rhs+=L*fluxdensity*w
                end
                mass\rhs
            end
            p8=project(8);values=project(12)
            push!(projection_checks,(;element=e,edge=j,absolute_8_12_difference_m2=maximum(abs,values-p8),values))
        end
        for k in 1:2
            P.fix!(c,dm.F[2j-2+k,e],dm.signs[2j-2+k,e]*values[k])
        end
    end
    A=P.curved_conservative_matrix(mesh,dm,f.mats,2pi;ps=m.G,nq)
    T,g=P.conservative_transformation(dm,c);diagnostics=Dict{String,Any}()
    x,nred=P.solve_constrained(A,zeros(ComplexF64,dm.n),T,g;refine=3,diagnostics)
    diagnostics["outer_flux_projection"]=projection_checks
    diagnostics["outer_flux_projection_definition"]="Reference-edge L2 projection of exact continuum relative normal flux density on actual Q9 mapped curve; 8/12 quadrature agreement recorded. Entire sealed trace set to zero."
    save_result("curved_solution_$(hydraulic_suffix(f))_assembly$(nq)",(;x,nt=f.segments,h=f.h,nq,liner_elements=f.liner_elements,far_max=f.far_max,
        scope="Complete primary solution and immutable snapshot DOF definitions; saved for later read-only audits."))
    (;x,nred,diagnostics,matrix=A)
end

function curved_hydraulic_sample(f,x,e,xi,eta,w)
    nd=f.mesh.E[:,e];X=f.mesh.X[:,nd];v=P.curved_conservative_fields(f.mesh,f.dm,x,f.mats,e,xi,eta;ps=f.m.G)
    N,dN=P.shape_q9(xi,eta);position=[sum(N[k]*X[j,k] for k in eachindex(N)) for j in 1:2]
    dp=zeros(2,4)
    for k in 1:4
        sx,sy=P.REF_XI[k],P.REF_ETA[k]
        dp[1,k]=sx*(1+sy*eta)/4;dp[2,k]=sy*(1+sx*xi)/4
    end
    grad=transpose(X*transpose(dN))\(dp*(f.m.G*x[f.dm.P[:,e]]))
    radius=hypot(position...);direction=position/radius;tangent=[-direction[2],direction[1]]
    (;radius,x=position[1],y=position[2],weight=w*v.detJ,U=v.U,relative=v.r,p=v.p,gradp=grad,
        radial_relative=sum(v.r.*direction),tangential_relative=sum(v.r.*tangent),e,xi,eta)
end

function curved_hydraulic_mechanics(f,run,reference;nq=7)
    mesh,dm,mats=f.mesh,f.dm,f.mats;w=2pi;soil=f.m
    stress(v,m)=P.lame(m)*tr(v.gU)*Matrix{ComplexF64}(I,2,2)+m.G*(v.gU+transpose(v.gU))-(m isa Biot ? m.alpha*v.p : 0im)*Matrix{ComplexF64}(I,2,2)
    Es=Ef=Ek=Darcy=0.;gx,gw=P.gauss1d(nq)
    for e in axes(mesh.E,2),(xi,eta,weight) in P.gauss2d(nq)
        m=mats[mesh.mat[e]];v=P.curved_conservative_fields(mesh,dm,run.x,mats,e,xi,eta;ps=soil.G)
        eps=(v.gU+transpose(v.gU))/2;wt=weight*v.detJ
        Es+=(P.lame(m)*abs2(tr(v.gU))+2m.G*sum(abs2,eps))*wt/4
        kinetic=P.density(m)*sum(abs2,v.U)
        if m isa Biot
            Ef+=m.invM*abs2(v.p)*wt/4
            kinetic+=2m.rho_f*real(dot(v.U,v.r))+m.tau*m.rho_f/m.n*sum(abs2,v.r)
            Darcy+=w^2*m.rho_f*m.g/m.kD*sum(abs2,v.r)*wt/2
        end
        Ek+=w^2*kinetic*wt/4
    end
    S=0im
    # Only the imposed outer boundary injects power. The opening is traction-free,
    # and the bonded sealed interface cancels its mechanical powers, qn=0.
    for os in dm.owners
        length(os)==1 || continue
        e,j=only(os);nd=mesh.E[:,e]
        all(k->k in mesh.sets[:outer],nd[collect(P.RT_EDGES[j])]) || continue
        X=mesh.X[:,nd]
        for (s,weight) in zip(gx,gw)
            xi,eta=j==1 ? (s,-1.) : j==2 ? (1.,s) : j==3 ? (s,1.) : (-1.,s)
            v=P.curved_conservative_fields(mesh,dm,run.x,mats,e,xi,eta;ps=soil.G)
            _,dN=P.shape_q9(xi,eta);t=X*dN[j in (1,3) ? 1 : 2,:]
            normal=j in (1,2) ? [t[2],-t[1]] : [-t[2],t[1]]
            traction=stress(v,soil)*normal;velocity=-im*w*v.U;qn=-im*w*sum(v.r.*normal)
            S+=(sum(traction.*conj.(velocity))-v.p*conj(qn))*weight/2
        end
    end
    # Work of algebraic reactions includes RT face coefficients in their own dual units.
    # This is a discrete identity check, kept separate from physical stress/pressure traces.
    reaction=-P.accurate_residual(run.matrix,run.x,zeros(ComplexF64,dm.n))
    outerU=vec(dm.U[:,mesh.sets[:outer]]);outerF=Int[]
    for os in dm.owners
        length(os)==1 || continue
        e,j=only(os);nd=mesh.E[:,e]
        all(k->k in mesh.sets[:outer],nd[collect(P.RT_EDGES[j])]) || continue
        append!(outerF,dm.F[2j-1:2j,e])
    end
    imposed=unique(vcat(outerU,outerF))
    discrete_S=dot(-im*w*run.x[imposed],reaction[imposed])/2
    physical_dofs=unique(vcat(vec(dm.U),filter(>(0),vec(dm.F)),filter(>(0),vec(dm.interior))))
    free=setdiff(physical_dofs,imposed)
    free_reaction_work=dot(-im*w*run.x[free],reaction[free])/2
    pressure_dofs=filter(>(0),vec(dm.P))
    pressure_row_residual=maximum(abs,reaction[pressure_dofs];init=0.)
    inner_S=0im;soil_interface_S=0im;liner_interface_S=0im
    function mechanical_edge_power(e,xi,eta,normal_coordinate_sign,weight)
        X=mesh.X[:,mesh.E[:,e]];v=P.curved_conservative_fields(mesh,dm,run.x,mats,e,xi,eta;ps=soil.G)
        _,dN=P.shape_q9(xi,eta);t=X*dN[2,:];normal=normal_coordinate_sign*[t[2],-t[1]]
        sum((stress(v,mats[mesh.mat[e]])*normal).*conj.(-im*w*v.U))*weight/2
    end
    for k in 1:f.segments,(eta,weight) in zip(gx,gw)
        inner_S+=mechanical_edge_power(k,-1.,eta,-1.,weight)
        soil_interface_S+=mechanical_edge_power(f.liner_elements*f.segments+k,-1.,eta,-1.,weight)
        liner_interface_S+=mechanical_edge_power((f.liner_elements-1)*f.segments+k,1.,eta,1.,weight)
    end
    traction2=0.;reference2=0.;maxtraction=0.;Ujump=0.;length_wall=0.
    t_ref=abs(reference.refs["2.000000000000"].total[4])
    samples=Any[]
    for k in 1:f.segments,(eta,weight) in zip(gx,gw)
        es=f.liner_elements*f.segments+k;el=(f.liner_elements-1)*f.segments+k
        vs=P.curved_conservative_fields(mesh,dm,run.x,mats,es,-1.,eta;ps=soil.G)
        vl=P.curved_conservative_fields(mesh,dm,run.x,mats,el,1.,eta;ps=soil.G)
        X=mesh.X[:,mesh.E[:,el]];_,dN=P.shape_q9(1.,eta);t=X*dN[2,:];normal=[t[2],-t[1]];jac=norm(normal);normal/=jac
        jump=(stress(vs,soil)-stress(vl,mats[2]))*normal
        traction2+=sum(abs2,jump)*weight*jac;reference2+=t_ref^2*weight*jac;length_wall+=weight*jac
        maxtraction=max(maxtraction,norm(jump));Ujump=max(Ujump,norm(vs.U-vl.U))
        push!(samples,(;eta,es,el,soil_traction=stress(vs,soil)*normal,liner_traction=stress(vl,mats[2])*normal,jump))
    end
    save_result("g43_raw_mechanics_$(hydraulic_suffix(f))_q$(nq)",(;samples))
    (;skeleton_average_J_per_m=Es,storage_average_J_per_m=Ef,kinetic_average_J_per_m=Ek,Darcy_average_W_per_m=Darcy,
      physical_outer_complex_power_W_per_m=S,discrete_reaction_complex_power_W_per_m=discrete_S,
      free_kinematic_reaction_work_W_per_m=free_reaction_work,pressure_row_maximum_scaled_residual=pressure_row_residual,
      inner_liner_raw_complex_power_W_per_m=inner_S,soil_interface_raw_complex_power_W_per_m=soil_interface_S,
      liner_interface_raw_complex_power_W_per_m=liner_interface_S,
      raw_interface_power_sum_W_per_m=soil_interface_S+liner_interface_S,
      physical_dissipation_relative=abs(real(S)-Darcy)/Darcy,
      physical_reactive_absolute_W_per_m=abs(imag(S)-2w*(Es+Ef-Ek)),
      discrete_dissipation_relative=abs(real(discrete_S)-Darcy)/Darcy,
      discrete_reactive_absolute_W_per_m=abs(imag(discrete_S)-2w*(Es+Ef-Ek)),
      interface_total_traction_jump_L2_percent=100sqrt(traction2/reference2),
      interface_total_traction_jump_maximum_percent=100maxtraction/t_ref,
      interface_total_traction_reference_peak_Pa=t_ref,interface_total_traction_jump_absolute_Pa=maxtraction,
      interface_traction_definition="Soil minus liner traction on common liner-outward normal; norm equals outward traction-sum defect, sign reversed.",
      bonded_U_jump_m=Ujump,length_wall_m=length_wall,
      scope="Raw total stress/pressure boundary traces versus independently integrated stored/kinetic/Darcy terms. Discrete work includes imposed physical U/RT-face DOFs only, never pressure-row pseudo-velocity. Inner/interface powers reported separately, not added to external work to force acceptance. Interior DG pressure/stress jumps remain finite-discretization effects, not physical Darcy. Harmonic axisymmetric annulus only.")
end
