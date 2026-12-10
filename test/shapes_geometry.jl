# Shapes S0: exact wall paths, curved-beam observer patch tests and the Eca-Hoekstra estimator (no FE solve).
include(joinpath(@__DIR__, "common.jl"))

function shapes_geometry_test()
    rec = Dict{String,Any}()
    @testset "Wall paths" begin
        c = P.circle_path((0.3, -4.0), 2.0)
        @test c.L ≈ 4pi rtol = 1e-14
        @test c.area ≈ 4pi rtol = 1e-13
        @test all(isapprox.(c.center, (0.3, -4.0); atol=1e-12)) && isempty(c.joins)
        # Ellipse perimeter: Gauss-Kummer series in h = ((a-b)/(a+b))^2
        a, b = 2.0, 1.0; hh = ((a - b) / (a + b))^2
        series = sum((binomial(BigInt(2k), BigInt(k)) // (BigInt(4)^k * (2k - 1)))^2 * big(hh)^k for k in 0:60)
        e = P.ellipse_path((0.0, 0.0), a, b)
        @test e.L ≈ Float64(pi * (a + b) * series) rtol = 1e-13
        @test e.area ≈ pi * a * b rtol = 1e-13
        r = P.rounded_rectangle_path((0.0, -4.0), 2.0, 1.5, 0.2)
        @test r.L ≈ 4 * 1.8 + 4 * 1.3 + 2pi * 0.2 rtol = 1e-14
        @test r.area ≈ 4 * 2 * 1.5 - (4 - pi) * 0.2^2 rtol = 1e-13
        @test length(r.joins) == 8
        h = P.horseshoe_path((0.0, 0.0), 1.0; depth=1.0, Ri=3.0, rc=0.25)
        @test length(h.joins) == 6
        # area against a fine polygon of exact points
        pts = [P.path_eval(h, s).x for s in range(0, h.L; length=200001)[1:end-1]]
        poly = sum(pts[i][1] * pts[mod1(i + 1, end)][2] - pts[mod1(i + 1, end)][1] * pts[i][2] for i in eachindex(pts)) / 2
        @test h.area ≈ poly rtol = 1e-9
        @test minimum(q[2] for q in pts) ≈ -1.0 atol = 1e-9
        @test maximum(q[2] for q in pts) ≈ 1.0 atol = 1e-9
        @test maximum(abs(q[1]) for q in pts) ≈ 1.0 atol = 1e-9
        hc = P.horseshoe_path((0.0, 0.0), 1.0; depth=1.2, Ri=3.0, rc=0.25, Rw=2.0)
        @test length(hc.joins) == 6 && hc.area > 0
        # projection round trip and curvature of offsets
        maxerr = 0.0
        for path in (c, e, r, h, hc), s in range(0, path.L; length=97)[1:end-1], d in (-0.05, 0.0, 0.07)
            w = P.path_eval(path, s; d); q = P.path_project(path, w.x)
            maxerr = max(maxerr, abs(rem(q.s - mod(s, path.L) + path.L / 2, path.L) - path.L / 2), abs(q.d - d))
        end
        @test maxerr < 1e-10
        rec["projection_roundtrip"] = maxerr
        # mid-surface arc length of a circle offset
        @test P.offset_arclength(c, c.L / 3; d=-0.05) ≈ (2 - 0.05) / 2 * c.L / 3 rtol = 1e-13
        rec["horseshoe_area_unit"] = h.area; rec["rounded_rectangle_perimeter"] = r.L
    end
    @testset "Opening specification" begin
        o = P.opening_spec((; shape=:horseshoe, center=(0.0, -4.0), R=1.9, tl=0.1, Nth=64, Nl=4, Ls=3.0,
            profile=Dict("depth" => 1.9, "Ri" => 5.7, "rc" => 0.475, "Rw" => nothing)))
        @test o.profile.Rw == Inf && o.aspect ≈ 1.0
        @test P.opening_path(o).shape === :horseshoe
        @test_throws ArgumentError P.opening_spec((; shape=:horseshoe, center=(0.0, -4.0), R=1.9, tl=0.6, Nth=64, Nl=4, Ls=3.0,
            profile=(; depth=1.9, Ri=5.7, rc=0.475)))
        @test_throws ArgumentError P.opening_spec((; shape=:ellipse, center=(0.0, 0.0), R=2.0, aspect=0.5, tl=0.6, Nth=64, Nl=4, Ls=3.0))
        @test_throws ArgumentError P.opening_mesh(; openings=[(; shape=:ellipse, center=(0.0, -4.0), R=2.0, aspect=0.5, tl=0.1, Nth=64, Nl=4, Ls=3.0)])
        # existing shapes keep their exact specification fields
        oc = P.opening_spec((; shape=:circle, center=(0.0, -4.0), R=2.0, tl=0.1))
        @test !haskey(oc, :profile)
    end
    @testset "Curved-beam observer: affine fields and ring resultants" begin
        m = P.opening_mesh(; openings=[(; R=2.0, center=(0.0, -4.0), tl=0.1, Nth=64, Nl=4, Ls=2.6, dr_wall=0.02)],
            halfspace=true, a=8.0, d=12.0, Lx=10.0, Ly=14.0, Lpml=4.0, Npml=4, hmax=1.5)
        soil = P.production_material(); lin = P.Elastic(E=2.6e9, nu=0.2, rho=2500.0)
        mats = Any[soil, lin]; dm = P.build_dofs(m, mats); x = zeros(ComplexF64, dm.n)
        ax, ay, gxy = 1e-5, -2e-6, 3e-6
        for k in axes(m.X, 2)
            x[dm.U[1, k]] = ax * m.X[1, k] + gxy * m.X[2, k]; x[dm.U[2, k]] = ay * m.X[2, k]
        end
        lam = P.lame(lin); G = lin.G
        st = [lam * (ax + ay) + 2G * ax G * gxy; G * gxy lam * (ax + ay) + 2G * ay]
        path = P.opening_path(only(m.info[:openings]))
        s = range(0, path.L; length=181)[1:end-1]
        beam = P.curved_beam_sections(m, dm, mats, x; path, tl=0.1, elements=m.info[:liner_elements][1], s)
        hoop(i) = (t = [-beam.normal[i][2], beam.normal[i][1]]; dot(t, st * t))
        nerr = maximum(abs(beam.N[i] - hoop(i) * (beam.outer_offset[i] - beam.inner_offset[i])) for i in eachindex(s)) / (norm(st) * 0.1)
        merr = maximum(abs(beam.M[i] - hoop(i) * (beam.outer_offset[i]^2 - beam.inner_offset[i]^2) / 2) for i in eachindex(s)) / (norm(st) * 0.01)
        rec["affine"] = (; nerr, merr, thickness_dev=maximum(abs.(beam.thickness .- 0.1)))
        @test nerr < 1e-9 && merr < 1e-9
        @test maximum(abs.(beam.thickness .- 0.1)) < 1e-6
        # a non-affine field: compare with the ring-resultant observer at the nodal angles of the same mesh
        for k in axes(m.X, 2)
            X, Y = m.X[1, k] / 2, (m.X[2, k] + 4.0) / 2
            x[dm.U[1, k]] = 1e-5 * (X^2 * Y + X^3); x[dm.U[2, k]] = 1e-5 * (X^3 - 2Y^3 + X * Y^2)
        end
        ring = P.ring_resultants(m, dm, mats, x)
        th = ring.theta; sv = [mod(t, 2pi) * 2.0 for t in th]   # circle path starts at theta = 0, s = R theta
        beam2 = P.curved_beam_sections(m, dm, mats, x; path, tl=0.1, elements=m.info[:liner_elements][1], s=sv)
        dN = maximum(abs.(beam2.N .- ring.N)) / maximum(abs.(ring.N)); dM = maximum(abs.(beam2.M .- ring.M)) / maximum(abs.(ring.M))
        rec["ring_vs_curved_beam_synthetic"] = (; dN, dM, stations=length(th))
        println("ring vs curved beam (synthetic): dN=", dN, " dM=", dM)
        @test dN < 1e-2 && dM < 5e-2      # different recovery points (Barlow extrapolation vs direct); FE-solved check in S4c
        chords = P.chord_convergence(m, dm, mats, x; set=:liner_inner_1, mat=2, angles=[0.0, pi / 2], center=path.center)
        @test all(isfinite, abs.(chords.delta_d))
        # Barlow-point recovery (default general-wall observer) against the ring resultants at the element mid-angles
        rcv = P.curved_beam_recovered(m, dm, mats, x; path, tl=0.1, elements=m.info[:liner_elements][1], outer_set=:liner_outer_1, s=sv)
        k = [round(Int, mod(t + pi / 4, 2pi) * 64 / pi) for t in th]; mid = isodd.(k)
        rN = maximum(abs.(rcv.N[mid] .- ring.N[mid])) / maximum(abs.(ring.N)); rM = maximum(abs.(rcv.M[mid] .- ring.M[mid])) / maximum(abs.(ring.M))
        rec["ring_vs_recovered_synthetic_mid"] = (; dN=rN, dM=rM, columns=rcv.columns)
        println("ring vs recovered (synthetic, mid-angles): dN=", rN, " dM=", rM)
        @test rcv.columns == 64 && rN < 5e-3 && rM < 5e-3     # cubic against linear interpolation between Barlow stations
        # with two-point (linear) interpolation the mid-angle value is the mean of the two Barlow sections of the column,
        # i.e. the ring-resultant value (N to 1e-6). M differs by O(dtheta^4): the ring observer maps the off-node
        # isoparametric points back to the true radius (arc factor), the sections use the physical points (Nth = 64
        # here; 1e-6 on the Nth = 192 solved mesh of the first (c1) run)
        for (ng, tol) in ((5, 1e-3), (2, 1e-3))
            rl = P.curved_beam_recovered(m, dm, mats, x; path, tl=0.1, elements=m.info[:liner_elements][1], outer_set=:liner_outer_1, s=sv, npts=2, ngp=ng)
            lN = maximum(abs.(rl.N[mid] .- ring.N[mid])) / maximum(abs.(ring.N)); lM = maximum(abs.(rl.M[mid] .- ring.M[mid])) / maximum(abs.(ring.M))
            rec["ring_vs_recovered_linear_ngp$(ng)_synthetic_mid"] = (; dN=lN, dM=lM)
            println("ring vs recovered, linear, ngp=$ng (synthetic, mid-angles): dN=", lN, " dM=", lM)
            @test lN < 1e-5 && lM < tol
        end
    end
    @testset "Arc-length interpolation between curvature jumps" begin
        r = P.rounded_rectangle_path((0.0, -4.0), 2.0, 1.5, 0.2)
        J = sort([j.s for j in r.joins]); L = r.L
        piece(v) = (k = findlast(<=(mod(v, L)), J); k === nothing ? length(J) : k)
        # a different cubic on every piece (local coordinate from the piece start) is reproduced exactly
        f(v) = (k = piece(v); u = mod(v - J[k], L); (1 + k) + 0.3k * u - 0.2u^2 + 0.05k * u^3)
        sb = sort(vcat([J[k] .+ mod(J[mod1(k + 1, end)] - J[k], L) .* range(0.05, 0.95; length=7) for k in eachindex(J)]...)) .% L
        st = range(0, L; length=401)[1:end-1]
        v = P.wall_interpolate(r, sb, f.(sb), st)
        @test maximum(abs.(v .- f.(st))) < 1e-10
        # at a jump the two one-sided values are averaged
        vj = P.wall_interpolate(r, sb, f.(sb), [J[3]])
        fl = (u = mod(J[3] - J[2], L); (1 + 2) + 0.6u - 0.2u^2 + 0.1u^3)
        @test abs(vj[1] - (f(J[3]) + fl) / 2) < 1e-10
        c = P.circle_path((0.0, -4.0), 2.0); sc = sort(mod.((1:60) .* 0.6180339887498949 .* c.L, c.L))
        g(v) = cos(v / 2) + 0.1sin(3v / 2)
        @test maximum(abs.(P.wall_interpolate(c, sc, g.(sc), st ./ L .* c.L) .- g.(st ./ L .* c.L))) < 5e-3
    end
    @testset "Eca-Hoekstra estimator" begin
        h = [1.0, 1.5, 2.0, 2.5]
        g = P.grid_uncertainty(h, 1 .+ 0.02 .* h .^ 2)
        @test abs(g.p - 2) < 1e-3 && abs(g.phi0 - 1) < 1e-9 && g.fit === :RE
        g1 = P.grid_uncertainty(h, 1 .+ 0.02 .* h)
        @test abs(g1.p - 1) < 1e-3 && g1.U >= 0.02 * 1.25 * (1 - 1e-6)
        g3 = P.grid_uncertainty(h, 1 .+ 0.02 .* h .^ 3)
        @test g3.Fs == 3.0
        rec["eca_hoekstra_samples"] = (; p2=g.p, U2=g.U, p1=g1.p, U1=g1.U, p3=g3.p, U3=g3.U, fit3=g3.fit)
    end
    save_result("shapes_S0_geometry", merge(rec, Dict("pass" => true, "FE_solves" => 0)))
end
shapes_geometry_test()
