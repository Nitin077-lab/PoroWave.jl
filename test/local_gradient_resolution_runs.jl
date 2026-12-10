# Matched 2D confirmation after the independent radial design experiment.
# No gradient recovery, constitutive fitting, or change of reference norms.
include("annulus_hydraulic_runs.jl")
include("curved_hydraulic_runs.jl")
include("interface_power_runs.jl")

function local_gradient_radii(h;liner_elements=8)
    r=[2.]
    while r[end]<2.05-1e-12;push!(r,min(2.05,r[end]+h));end
    step=h
    while r[end]<3-1e-12;step=min(.0125,1.15step);push!(r,min(3.,r[end]+step));end
    while r[end]<8-1e-12;step=min(.125,1.15step);push!(r,min(8.,r[end]+step));end
    vcat(collect(range(1.9,2.;length=liner_elements+1))[1:end-1],r)
end
function gradient_endpoints(f,run,ref)
    omega=2pi;m=f.m;d=omega^2*m.tau*m.rho_f/m.n+im*omega*m.rho_f*m.g/m.kD
    result=Dict{String,Any}()
    for region in ("all_soil","fixed_wall_band")
        peaks=zeros(3)
        for key in ref.normalization
            region=="fixed_wall_band" && parse(Float64,key)>2.05+1e-10 && continue
            ex=ref.refs[key];ri=ex.relative-m.n*(ex.incident[2]-ex.incident[1])
            peaks=max.(peaks,abs.([ex.total[3]-ex.incident[3],ex.gradp,d*ri]))
        end
        errors=zeros(3);count=0
        for e in axes(f.mesh.E,2)
            f.mesh.mat[e]==1 || continue
            for xi in (-1.,1.),eta in first(P.gauss1d(7))
                s=curved_hydraulic_sample(f,run.x,e,xi,eta,0.)
                region=="fixed_wall_band" && s.radius>2.05+1e-10 && continue
                ex=ref.refs[@sprintf("%.12f",s.radius)];direction=[s.x,s.y]/s.radius
                err=[abs(s.p-ex.total[3]),norm(s.gradp-ex.gradp*direction),norm(s.gradp-omega^2*m.rho_f*s.U-d*s.relative)]
                errors=max.(errors,err);count+=1
            end
        end
        result[region]=(;pressure_induced_percent=100errors[1]/peaks[1],raw_total_gradient_percent=100errors[2]/peaks[2],
            strong_momentum_induced_scale_percent=100errors[3]/peaks[3],absolute_errors=errors,fixed_peaks=peaks,samples=count,
            scope="Both radial sides of every cell at seven angular Gauss points. Includes discontinuous pressure/gradient traces; sampled maxima, not certified supremum bounds.")
    end
    result
end
