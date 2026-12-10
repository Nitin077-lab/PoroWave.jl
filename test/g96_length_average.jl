# G96 revision R1 (Dec 2026): averaging of the effective shear strain over a fixed physical length (eql_tunnel
# average = :length). length_average_operator(md, l):
#  (a) rows are nonnegative and sum to 1; a constant field is reproduced to round-off;
#  (b) support: S[i,j] > 0 exactly when the centroid distance is below l; the weight is the bell (1 - r^2/l^2)^2 A_j;
#  (c) l below the smallest centroid spacing gives the identity (element-wise update);
#  (d) mesh objectivity (l = 2 m, larger than the elements of both meshes, hmax 1.0 and 0.5): a smooth field averaged
#      on the two meshes agrees within 2 % of its range at common physical points (the centroids of the coarse mesh;
#      the fine-mesh average is evaluated there by a local quadratic least-squares fit), including the surface band
#      (top 1.5 m), where the averaging disk is cut by the free surface;
#  (e) continuous reference (l = 2 m, both meshes): the exact bell-weighted average of a linear field over the disk
#      cut by the free surface y = 0. Below the surface band it equals the field value at the centre; in the band it is
#      the field at the weighted centroid (x0, ybar) of the cut disk. The discrete average must lie within a quarter of
#      the largest element diameter of the window times |grad f| (centroid quadrature), at points whose window lies in
#      the soil (clear of the opening and the DRM boundary), with at least three points in the surface band.
include(joinpath(@__DIR__, "common.jl"))
using SparseArrays

g96 = Dict{String,Any}()
@testset "G96 fixed-length strain averaging" begin
    G, nu, n = 60e6, 0.3, 0.38; Ks, Kf = 36e9, 2.2e9
    Kd = 2G * (1 + nu) / (3(1 - 2nu)); a = 1 - Kd / Ks; M = 1 / (n / Kf + (a - n) / Ks)
    s0 = Biot(G=G, nu=nu, n=n, rho_s=2650.0, rho_f=1000.0, alpha=a, M=M, kD=1e-8)
    liner = Elastic(E=100 * 2G * (1 + nu), nu=0.2, rho=2500.0)
    mk(h) = P.fd_model(; soil=s0, liner, meshkw=P.eq_mesh_kwargs(; R=2.0, H=4.0, tl=0.1, Nth=32, Nl=2, hmax=h, dr_wall=0.08, Npml=8),
                       hydraulics=Dict(:wall => :sealed, :surface => :sealed))
    md = mk(1.0)
    l = 1.0
    S, area = P.length_average_operator(md, l)
    n_ = length(md.soil_int)
    C = [P.centroid(md.mesh, e) for e in md.soil_int]
    # (a)
    @test size(S) == (n_, n_) && all(nonzeros(S) .> 0)
    @test maximum(abs.(vec(sum(S; dims=2)) .- 1)) < 1e-13
    @test maximum(abs.(S * fill(3.7, n_) .- 3.7)) < 1e-12
    # (b) support and weights on 50 rows
    okS = true; okW = true
    for i in round.(Int, range(1, n_; length=50))
        row = S[i, :]
        for j in 1:n_
            r2 = sum(abs2, C[i] .- C[j])
            okS &= (row[j] > 0) == (r2 < l^2)
        end
        js = findall(!iszero, row); w = [area[j] * (1 - sum(abs2, C[i] .- C[j]) / l^2)^2 for j in js]
        okW &= maximum(abs.(row[js] .- w ./ sum(w))) < 1e-13
    end
    @test okS && okW
    # (c)
    dmin = minimum(sqrt(sum(abs2, C[i] .- C[j])) for i in 1:n_ for j in findall(!iszero, P.patch_average_operator(md)[1][i, :]) if j != i)
    S0, _ = P.length_average_operator(md, 0.99dmin)
    @test S0 == sparse(1.0I, n_, n_)
    # (d) smooth field, two meshes, l = 2 m; common points = coarse centroids, surface band included
    l2 = 2.0
    f(c) = sin(0.4c[1]) * exp(0.15c[2])
    md2 = mk(0.5)
    SA, _ = P.length_average_operator(md, l2); C1 = C
    SB, _ = P.length_average_operator(md2, l2); C2 = [P.centroid(md2.mesh, e) for e in md2.soil_int]
    g1 = SA * f.(C1); g2 = SB * f.(C2)
    xc = get(md.mesh.info, :xc, 0.0); yc = md.mesh.info[:yc]; R = md.mesh.info[:R]; tl = 0.1
    # the window of radius l2 stays in the soil: clear of the opening (soil from R + tl at most) and of the DRM boundary
    clear(mdx, e, c) = hypot(c[1] - xc, c[2] - yc) > R + tl + l2 + 0.1 && P.drm_distance(mdx, e) > l2 + 0.1
    # quadratic least-squares fit of the values v at the points Q within radius rad of c, evaluated at c
    function fit_at(c, Q, v; rad=1.2)
        nb = [j for j in eachindex(Q) if hypot(Q[j][1] - c[1], Q[j][2] - c[2]) < rad]
        length(nb) >= 8 || return nothing
        A = reduce(vcat, [(dx = Q[j][1] - c[1]; dy = Q[j][2] - c[2]; [1.0 dx dy dx^2 dx * dy dy^2]) for j in nb])
        coef = A \ v[nb]
        coef[1]
    end
    errs = Float64[]; serrs = Float64[]
    for (i, c) in enumerate(C1)
        clear(md, md.soil_int[i], c) || continue
        gb = fit_at(c, C2, g2)
        gb === nothing && continue
        e = abs(g1[i] - gb)
        push!(errs, e); c[2] > -1.5 && push!(serrs, e)
    end
    rng = maximum(f.(C1)) - minimum(f.(C1))
    g96["d_points"] = length(errs); g96["d_surface_points"] = length(serrs)
    g96["d_max_rel"] = isempty(errs) ? NaN : maximum(errs) / rng
    g96["d_surface_max_rel"] = isempty(serrs) ? NaN : maximum(serrs) / rng
    @test length(errs) >= 10 && length(serrs) >= 3
    @test maximum(errs) / rng < 0.02
    # (e) continuous reference of a linear field. The x-integral of the bell weight over the chord at height y is
    #     (16/15) s^5 / l^4 with s = sqrt(l^2 - (y - y0)^2), so ybar = int y s^5 dy / int s^5 dy over [y0 - l, min(0, y0 + l)]
    #     (composite Simpson rule, 4000 intervals; independent of the operator under test).
    lin(c) = 5.0 + 0.8c[1] - 1.1c[2]; glin = hypot(0.8, 1.1)
    function ybar(y0, l)
        lo = y0 - l; hi = min(0.0, y0 + l); N = 4000; h = (hi - lo) / N
        num = 0.0; den = 0.0
        for k in 0:N
            y = lo + k * h; wk = max(l^2 - (y - y0)^2, 0.0)^2.5 * (k == 0 || k == N ? 1 : isodd(k) ? 4 : 2)
            num += y * wk; den += wk
        end
        num / den
    end
    diam(mdx, e) = (Xe = mdx.mesh.X[:, mdx.mesh.E[1:4, e]]; maximum(hypot(Xe[1, p] - Xe[1, q], Xe[2, p] - Xe[2, q]) for p in 1:4, q in 1:4))
    function reference_check(mdx, Sx, Cx)
        St = sparse(transpose(Sx)); avg = Sx * lin.(Cx); dm_ = [diam(mdx, e) for e in mdx.soil_int]
        worst = 0.0; worst_surface = 0.0; nin = 0; nsurf = 0
        for (i, c) in enumerate(Cx)
            clear(mdx, mdx.soil_int[i], c) || continue
            ref = c[2] > -l2 ? lin((c[1], ybar(c[2], l2))) : lin(c)      # disk below the surface: the field value
            hwin = maximum(dm_[rowvals(St)[nzrange(St, i)]])
            q = abs(avg[i] - ref) / (glin * hwin)
            worst = max(worst, q)
            c[2] > -1.5 ? (nsurf += 1; worst_surface = max(worst_surface, q)) : (nin += 1)
        end
        (; worst, worst_surface, interior=nin, surface=nsurf)
    end
    for (name, mdx, Sx, Cx) in (("coarse", md, SA, C1), ("fine", md2, SB, C2))
        rc = reference_check(mdx, Sx, Cx)
        g96["e_" * name] = Dict(pairs(rc))
        @printf("G96 (e) %s mesh: %d interior and %d surface-band points, worst error / (|grad f| window diameter) %.3f (surface band %.3f)\n",
                name, rc.interior, rc.surface, rc.worst, rc.worst_surface)
        @test rc.interior >= 5 && rc.surface >= 3
        @test rc.worst <= 0.25
    end
end
save_result("g96_length_average", g96)
