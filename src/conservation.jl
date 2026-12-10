"""
    harmonic_budget(mesh, dm, mats, x, omega; ps=1, nq=4)

Independent physical-domain quadrature for complex amplitudes exp(-i*omega*t).
Returns cycle-mean stored strain/fluid/kinetic energy and Darcy power per unit
out-of-plane length, plus the integrated storage constraint (zero source).
Supports mixed Biot and undamped Elastic only. PML is deliberately rejected:
its artificial absorption is not physical Darcy dissipation. This diagnostic
alone is not a local conservation proof or a continuous-solution error bound.
"""
function harmonic_budget(mesh, dm, mats, x, omega; ps=1.0, nq=4)
    all(relative_inertia,mats) || throw(ArgumentError("Full-model energy identity is not an up-model energy qualification"))
    any(==(:pml),mesh.region) && throw(ArgumentError("exclude PML from physical energy budget"))
    omega >= 0 && isfinite(omega) || throw(ArgumentError("invalid frequency"))
    strain = fluid = kinetic = darcy = 0.0
    storage = 0im; storage_l2 = 0.0; volume = 0.0
    for e in axes(mesh.E,2)
        m = mats[mesh.mat[e]]
        (m isa Biot || m isa Elastic) || throw(ArgumentError("budget requires mixed Biot or undamped Elastic"))
        nodes = mesh.E[:,e]; X = mesh.X[:,nodes]; ue = x[elemdofs(dm,nodes,m)]
        for (xi,eta,w) in gauss2d(nq)
            fh = m isa Biot ? biot_point(X,m,ue,xi,eta;ps=ps) : elastic_point(X,m,ue,xi,eta)
            _,dN = shape(autoshp(X),xi,eta); detJ,_ = jacobian(X,dN)
            detJ > 0 || error("nonpositive quadrature Jacobian")
            wt = w*detJ; volume += wt
            ex,ey = fh.gU[1,1],fh.gU[2,2]; shear = (fh.gU[1,2]+fh.gU[2,1])/2
            strain += wt/4 * (lame(m)*abs2(ex+ey)+2m.G*(abs2(ex)+abs2(ey)+2abs2(shear)))
            if m isa Biot
                kinetic += wt*omega^2/4 * (mss(m)*sum(abs2,fh.U)+mff(m)*sum(abs2,fh.W)+2msf(m)*real(dot(fh.U,fh.W)))
                darcy += wt*omega^2/2*real(drag(m,omega))*sum(abs2,fh.W-fh.U)
                if !pressure_free(m)
                    fluid += wt/4*m.invM*abs2(fh.p)
                    residual = m.invM*fh.p+(m.alpha-m.n)*(ex+ey)+m.n*fh.divW
                    storage += wt*residual; storage_l2 += wt*abs2(residual)
                end
            else
                kinetic += wt*omega^2/4*m.rho*sum(abs2,fh.U)
            end
        end
    end
    (; strain,fluid,kinetic,darcy,stored=strain+fluid,storage_integral=storage,
       storage_l2=sqrt(storage_l2),volume)
end

"Cycle-mean mechanical power of raw U/W forces; pressure rows are NOT mechanical forces."
function harmonic_mechanical_power(dm::DofMap, x, force, omega)
    d = unique(vcat(vec(dm.U),filter(>(0),vec(dm.W))))
    real(dot(-im*omega .* x[d],force[d]))/2
end

"""
    local_fluid_balance(mesh, dm, mats, x; ps=1, nq=4, patches=nothing)

Integrate fluid content zeta = alpha*div(U) + p/M and outward relative
fluid displacement n*(W-U) independently over each element and its faces.
The zero-source harmonic balance is storage + outward = 0; multiply by
-i*omega to obtain a volume-rate defect. Quantities are per unit thickness.
`patches` contains element-index lists; summing signed face fluxes cancels
shared faces for continuous W/U and homogeneous porosity. At a material
interface the sum instead retains any physical normal-flux jump.

This reports raw finite-element flux, NOT an equilibrated reconstruction.
Continuous mixed pressure elements do not impose elementwise conservation.
It supports finite nonnegative invM (including zero), mixed Biot only, no PML.
"""
function local_fluid_balance(mesh, dm, mats, x; ps=1.0, nq=4, patches=nothing)
    any(==(:pml),mesh.region) && throw(ArgumentError("local physical balance excludes PML"))
    ne = size(mesh.E,2)
    storage = zeros(ComplexF64,ne); faces = zeros(ComplexF64,4,ne)
    direct = zeros(ComplexF64,ne); volume = zeros(ne)
    for e in 1:ne
        m = mats[mesh.mat[e]]
        m isa Biot && isfinite(m.invM) || throw(ArgumentError("mixed finite-storage Biot required"))
        nodes=mesh.E[:,e]; X=mesh.X[:,nodes]; ue=x[elemdofs(dm,nodes,m)]
        for (xi,eta,w) in gauss2d(nq)
            f=biot_point(X,m,ue,xi,eta;ps=ps)
            _,dN=shape(autoshp(X),xi,eta); detJ,_=jacobian(X,dN)
            detJ>0 || error("nonpositive quadrature Jacobian")
            wt=w*detJ; volume[e]+=wt
            du=tr(f.gU); z=m.alpha*du+m.invM*f.p
            storage[e]+=wt*z
            direct[e]+=wt*(z+m.n*(f.divW-du))
        end
        sg,wg=gauss1d(nq)
        for j in eachindex(sg), face in 1:4
            s=sg[j]
            xi,eta = face==1 ? (s,-1.0) : face==2 ? (1.0,s) : face==3 ? (s,1.0) : (-1.0,s)
            _,dN=shape(autoshp(X),xi,eta)
            tangent=X*vec(dN[isodd(face) ? 1 : 2,:])
            normal = face<=2 ? [tangent[2],-tangent[1]] : [-tangent[2],tangent[1]]
            f=biot_point(X,m,ue,xi,eta;ps=ps)
            faces[face,e]+=wg[j]*m.n*sum((f.W-f.U).*normal)
        end
    end
    outward=vec(sum(faces;dims=1)); defect=storage+outward
    patch_records=patches===nothing ? NamedTuple[] : map(patches) do ids
        isempty(ids) && throw(ArgumentError("empty patch"))
        length(unique(ids))==length(ids) || throw(ArgumentError("duplicate patch elements"))
        (;elements=collect(ids),storage=sum(storage[ids]),outward=sum(outward[ids]),
          defect=sum(defect[ids]),volume=sum(volume[ids]))
    end
    (;storage,faces,outward,defect,direct,volume,patches=patch_records,
      global_defect=sum(defect),divergence_theorem_defect=maximum(abs.(defect-direct)))
end
