# Graded absorbing layer for Abaqus/Standard time-domain runs with the U-W UEL (A5): the PML strips of
# tunnel_mesh are reused geometrically but carry real, velocity-proportional damping instead of complex stretching:
#     C_layer = a0(d) M + a1(d) K,   a0(d) = a0max * d^m,  a1(d) = a1max * d^m,
# d = normalized penetration (0 at the inner edge, 1 at the fixed outer edge), piecewise constant per element band
# (one band = one element column of the strip; a corner element takes the larger penetration). Each band maps to
# one *Uel property set (PROPS 11-12 of uw_v2.f). Implemented exactly in the frequency domain (C -> -i w C) and
# in the time domain (assemble_KCM).

"Band index (1..Npml) and normalized mid-penetration of each absorbing element; 0 for other elements."
function absorbing_bands(mesh::Mesh)
    x0 = mesh.info[:Lx]; y0 = -mesh.info[:Ly]; L = mesh.info[:Lpml]; Np = mesh.info[:Npml]
    band = zeros(Int, size(mesh.E, 2)); dmid = zeros(size(mesh.E, 2))
    for e in axes(mesh.E, 2)
        mesh.region[e] in (:pml, :absorb) || continue
        Xe = mesh.X[:, mesh.E[1:4, e]]
        xc = sum(Xe[1, :]) / 4; yc = sum(Xe[2, :]) / 4
        dx = max(abs(xc) - x0, 0.0) / L; dy = max(y0 - yc, 0.0) / L
        dd = max(dx, dy)
        band[e] = clamp(ceil(Int, dd * Np - 1e-9), 1, Np)
        dmid[e] = (band[e] - 0.5) / Np
    end
    band, dmid
end

"""
    absorbing_setup(; a0max, a1max=0.0, m=2, liner=false)

Returns a `setup!(mesh, mats)` hook for run_tunnel: relabels the strip elements :absorb, appends one damped
copy of the soil material per band (ids after soil/liner) and assigns the band materials.
"""
function absorbing_setup(; a0max, a1max=0.0, m=2)
    function setup!(mesh::Mesh, mats)
        soil = mats[1]
        soil isa UWQ8 || soil isa ElasticQ8R || error("absorbing layer implemented for UWQ8 / ElasticQ8R soil")
        band, dmid = absorbing_bands(mesh)
        Np = mesh.info[:Npml]
        length(mats) < 2 && push!(mats, nothing)     # id 2 is reserved for the liner (nothing when unlined)
        base = length(mats)
        for b in 1:Np
            dm_ = (b - 0.5) / Np
            push!(mats, with_damping(soil; a0=a0max * dm_^m, a1=a1max * dm_^m))
        end
        for e in axes(mesh.E, 2)
            band[e] > 0 || continue
            mesh.region[e] = :absorb
            mesh.mat[e] = base + band[e]
        end
        mesh.info[:absorbing] = (a0max=a0max, a1max=a1max, m=m, bands=Np, first_mat=base + 1)
        nothing
    end
end
with_damping(m::ElasticQ8R; a0=m.a0, a1=m.a1) = ElasticQ8R(m.e, m.nq_mass, a0, a1)
