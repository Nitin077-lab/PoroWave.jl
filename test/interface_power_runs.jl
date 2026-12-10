# Independent raw interface observer. Continuum fields are analytically continued
# to the actual polynomial interface; that geometry effect is reported separately.
function interface_power_observe(f,run,reference;nq=7)
    stress(v,m)=P.lame(m)*tr(v.gU)*Matrix{ComplexF64}(I,2,2)+m.G*(v.gU+transpose(v.gU))-(m isa Biot ? m.alpha*v.p : 0im)*Matrix{ComplexF64}(I,2,2)
    sums=zeros(2);den=zeros(2);maxima=zeros(2);phase=zeros(2);vel2=0.;velref2=0.;velmax=0.
    powers=zeros(ComplexF64,2);exactpowers=zeros(ComplexF64,2)
    traction_part=zeros(ComplexF64,2);velocity_part=zeros(ComplexF64,2);cross_part=zeros(ComplexF64,2)
    maxgeom=0.;rows=Any[];gx,gw=P.gauss1d(nq);omega=2*pi
    for k in 1:f.segments,(eta,weight) in zip(gx,gw)
        es=f.liner_elements*f.segments+k;el=(f.liner_elements-1)*f.segments+k
        X=f.mesh.X[:,f.mesh.E[:,el]];N,dN=P.shape_q9(1.,eta)
        pos=[sum(N[a]*X[j,a] for a in eachindex(N)) for j in 1:2]
        radius=hypot(pos...);er=pos/radius;et=[-er[2],er[1]]
        tangent=X*dN[2,:];normal=[tangent[2],-tangent[1]];jac=norm(normal);normal/=jac
        key=@sprintf("%.12f",radius);sref=reference.refs[key].total;lref=reference.liner_refs[key]
        maxgeom=max(maxgeom,abs(radius-2.))
        vs=P.curved_conservative_fields(f.mesh,f.dm,run.x,f.mats,es,-1.,eta;ps=f.m.G)
        vl=P.curved_conservative_fields(f.mesh,f.dm,run.x,f.mats,el,1.,eta;ps=f.m.G)
        for (j,v,m,ref,sign) in ((1,vs,f.mats[1],sref,-1.),(2,vl,f.mats[2],lref,1.))
            n=sign*normal;traction=stress(v,m)*n;velocity=-im*omega*v.U
            exactstress=ref[4]*(er*transpose(er))+ref[5]*(et*transpose(et))
            te=exactstress*n;ve=-im*omega*ref[1]*er;dt=traction-te;dv=velocity-ve
            wt=weight*jac;power=sum(traction.*conj.(velocity))*wt/2;exact=sum(te.*conj.(ve))*wt/2
            powers[j]+=power;exactpowers[j]+=exact
            traction_part[j]+=sum(dt.*conj.(ve))*wt/2
            velocity_part[j]+=sum(te.*conj.(dv))*wt/2
            cross_part[j]+=sum(dt.*conj.(dv))*wt/2
            sums[j]+=sum(abs2,dt)*wt;den[j]+=sum(abs2,te)*wt;maxima[j]=max(maxima[j],norm(dt))
            tn=sum(traction.*er);tne=sum(te.*er);phase[j]=max(phase[j],abs(angle(tn/tne)))
            if j==1
                vel2+=sum(abs2,dv)*wt;velref2+=sum(abs2,ve)*wt;velmax=max(velmax,norm(dv))
            end
            push!(rows,(;side=j==1 ? "soil" : "liner",element=j==1 ? es : el,eta,radius,normal=n,traction,exact_traction=te,
                velocity,exact_velocity=ve,complex_power_contribution=power,exact_power_contribution=exact))
        end
    end
    fixed_traction=abs(reference.refs["2.000000000000"].total[4]);fixed_velocity=omega*abs(reference.refs["2.000000000000"].total[1])
    result=(;traction_L2_percent=100sqrt.(sums./den),traction_sampled_maximum_percent=100maxima/fixed_traction,
        traction_absolute_maximum_Pa=maxima,maximum_radial_traction_phase_error_rad=phase,
        velocity_L2_percent=100sqrt(vel2/velref2),velocity_sampled_maximum_percent=100velmax/fixed_velocity,
        raw_complex_power_W_per_m=powers,exact_continued_complex_power_W_per_m=exactpowers,
        power_error_from_traction_W_per_m=traction_part,power_error_from_velocity_W_per_m=velocity_part,
        power_error_cross_term_W_per_m=cross_part,
        decomposition_remainder_W_per_m=powers-exactpowers-traction_part-velocity_part-cross_part,
        maximum_circle_geometry_departure_m=maxgeom,
        scope="Raw independent soil/liner traction, velocity and complex-power error split. Reference analytically continued to actual mapped interface; exact continued power sum is a geometry diagnostic, not a corrected numerical result.")
    save_result("g44_interface_$(hydraulic_suffix(f))_q$(nq)",(;result,rows))
    result
end
