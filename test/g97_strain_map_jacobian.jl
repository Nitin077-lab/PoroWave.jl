# G97 revision R1 (Dec 2026): the equivalent-linear update as a map of the log effective strain, and the Arnoldi
# estimate of the eigenvalues of its Jacobian.
#  (a) eql_strain_map(s1) reproduces the second solve of eql_tunnel (variable = :strain, relax 1, zone weights), where
#      s1 = log(Rgamma gamma_max) of the first solve: peak strains, G/G0 and damping agree to round-off; a plain run
#      (weight nothing, relax 1) stopped at maxit = 1 returns as its next state exactly the unweighted target values;
#  (b) eql_jacobian_arnoldi on an affine map F(s) = A s + b with known nonsymmetric A (a complex pair, one eigenvalue
#      of modulus above one) recovers the eigenvalues to 1e-8 with k = n, and the largest to 1e-2 with k = 8 (with its
#      Ritz residual reported);
#  (c) masked estimate: only the elements of `mask` are perturbed and read, so the estimate is the spectrum of the
#      masked block J[mask, mask]. A dominant complex pair 0.9 +- 0.6i (modulus 1.08) inside the block is recovered
#      (values to 1e-8, Ritz vector to 1e-6), an eigenvalue -3 of the excluded elements (coupled to the block both
#      ways) does not appear, and the returned Ritz vector is exactly zero outside the mask.
include(joinpath(@__DIR__, "common.jl"))

g97 = Dict{String,Any}()
@testset "G97 EQL strain map and Jacobian" begin
    # (b) first: cheap
    n = 12
    Q = [sin(0.37i * j + 0.1i) for i in 1:n, j in 1:n] + 3I
    D = zeros(n, n); D[1, 1] = -1.6; D[2, 2] = 0.5; D[2, 3] = 0.7; D[3, 2] = -0.7; D[3, 3] = 0.5
    for i in 4:n; D[i, i] = 0.05i * (-1)^i; end
    A = Q * D / Q; b = collect(1.0:n)
    F(s) = A * s .+ b
    ja = P.eql_jacobian_arnoldi(F, zeros(n); k=n, eps=1.0)
    ev = sort(eigvals(A); by=abs, rev=true)
    @test maximum(abs.(sort(ja.values; by=z -> (round(abs(z); digits=8), imag(z))) .- sort(ev; by=z -> (round(abs(z); digits=8), imag(z))))) < 1e-8
    jb = P.eql_jacobian_arnoldi(F, zeros(n); k=8, eps=1.0)
    g97["b_largest"] = jb.values[1]
    @test abs(jb.values[1] - (-1.6)) < 1e-2                 # 8 steps on a 12-dimensional nonnormal map: 8e-4 seen
    @test jb.ritz_residuals[1] < 0.5 && ja.ritz_residuals[1] < 1e-10
    g97["b_largest_real"] = real(jb.values[1])
    # (c) masked complex mode
    nm = 10; mask = trues(nm); mask[[3, 7]] .= false; idx = findall(mask); out = findall(.!mask); mm = length(idx)
    Qm = [sin(0.37i * j + 0.1i) for i in 1:mm, j in 1:mm] + 3I
    Dm = zeros(mm, mm); Dm[1, 1] = 0.9; Dm[1, 2] = 0.6; Dm[2, 1] = -0.6; Dm[2, 2] = 0.9
    for i in 3:mm; Dm[i, i] = 0.08i * (-1)^i; end                  # moduli 0.24 to 0.64
    Am = zeros(nm, nm); Am[idx, idx] = Qm * Dm / Qm
    for j in out
        Am[j, j] = -3.0; Am[idx, j] .= 0.4; Am[j, idx] .= 0.7       # excluded elements, coupled to the block both ways
    end
    bm = collect(range(-1.0, 1.0; length=nm))
    Fm(s) = Am * s .+ bm
    jm = P.eql_jacobian_arnoldi(Fm, zeros(nm); k=mm, eps=1.0, mask)
    Eb = eigen(Am[idx, idx])
    @test jm.k == mm && length(jm.values) == mm
    @test maximum(minimum(abs.(z .- Eb.values)) for z in jm.values) < 1e-8
    @test maximum(minimum(abs.(e .- jm.values)) for e in Eb.values) < 1e-8
    @test abs(real(jm.values[1]) - 0.9) < 1e-8 && abs(abs(imag(jm.values[1])) - 0.6) < 1e-8 && abs(jm.values[2] - conj(jm.values[1])) < 1e-8
    @test all(abs.(jm.values .+ 3.0) .> 0.5)
    @test all(iszero, jm.vector[out]) && all(iszero, jm.vector_im[out])
    ve = Eb.vectors[:, argmin(abs.(Eb.values .- jm.values[1]))]; ve = ve ./ ve[argmax(abs.(ve))]
    g97["c_vector_error"] = maximum(abs.(complex.(jm.vector[idx], jm.vector_im[idx]) .- ve))
    @test g97["c_vector_error"] < 1e-6
    g97["c_masked_pair_abs"] = abs(jm.values[1]); g97["c_masked_pair_real"] = real(jm.values[1])
    # (a) model of G95
    G, nu, nn = 60e6, 0.3, 0.38; Ks, Kf = 36e9, 2.2e9
    Kd = 2G * (1 + nu) / (3(1 - 2nu)); a = 1 - Kd / Ks; M = 1 / (nn / Kf + (a - nn) / Ks)
    s0 = Biot(G=G, nu=nu, n=nn, rho_s=2650.0, rho_f=1000.0, alpha=a, M=M, kD=1e-8)
    liner = Elastic(E=100 * 2G * (1 + nu), nu=0.2, rho=2500.0)
    md = P.fd_model(; soil=s0, liner, meshkw=P.eq_mesh_kwargs(; R=2.0, H=4.0, tl=0.1, Nth=32, Nl=2, hmax=1.0, dr_wall=0.08, Npml=8),
                    hydraulics=Dict(:wall => :sealed, :surface => :sealed))
    dt = 0.01; N = 2048
    acc = [3.0 * P.ricker(t, 2.0, 1.5) for t in (0:N-1) .* dt]
    sp = P.record_spectrum(acc, dt; N)
    tp(f) = P.band_taper(f; hp=(0.4, 0.5), lp=(8.0, 9.0))
    fc = collect(0.4:0.2:9.0)
    yl = P.mesh_ylines(md)
    cv = [DarendeliCurves(; sigma_m=P.geostatic_mean_stress(s0, -(p + q) / 2)) for (p, q) in zip(yl[1:end-1], yl[2:end])]
    col = P.column_eql(s0, yl, cv, sp; Rgamma=0.65, taper=tp).column
    cof(i) = DarendeliCurves(; sigma_m=P.geostatic_mean_stress(s0, max(-P.centroid(md.mesh, md.soil_int[i])[2], 0.1)))
    w = P.eql_zone_weights(md; b0=1.0, bt=1.0)
    r = P.eql_tunnel(md, col, cof, sp, fc; Rgamma=0.65, taper=tp, maxit=2, tol=1e-12, weight=w, variable=:strain)
    @test length(r.history) == 2
    s1 = log.(clamp.(0.65 .* r.history[1].gamma_max, P.GAMMA_FLOOR, 1.0))
    m = P.eql_strain_map(md, col, cof, sp, fc, s1; Rgamma=0.65, weight=w, taper=tp)
    g97["a_gamma_rel"] = maximum(abs.(m.gmax .- r.history[2].gamma_max)) / maximum(r.history[2].gamma_max)
    g97["a_GG"] = maximum(abs.(m.GG .- r.history[2].GG))
    g97["a_xi"] = maximum(abs.(m.xi .- r.history[2].xi))
    @test g97["a_gamma_rel"] < 1e-10 && g97["a_GG"] < 1e-12 && g97["a_xi"] < 1e-12
    g97["a_gamma_max_peak"] = maximum(r.history[2].gamma_max); g97["a_GG_min"] = minimum(r.history[2].GG)
    # plain run (weight nothing, relax 1), stopped unconverged after one solve: the next state is the target itself
    rp = P.eql_tunnel(md, col, cof, sp, fc; Rgamma=0.65, taper=tp, maxit=1, tol=1e-12)
    @test !rp.converged && rp.iterations == 1
    @test rp.GG_next == rp.GG_target && rp.xi_next == rp.xi_target
    @test rp.GG == rp.rowGG && rp.xi == rp.rowxi                  # the solved state is the row (column) state
    g97["plain_GG_target_min"] = minimum(rp.GG_target)
    # averaged update (average = :length, l = 1.5 m): the map with the same operator reproduces the second solve
    ra = P.eql_tunnel(md, col, cof, sp, fc; Rgamma=0.65, taper=tp, maxit=2, tol=1e-12, weight=w, variable=:strain,
                      average=:length, avg_length=1.5)
    Sl = P.length_average_operator(md, 1.5)[1]
    sa = log.(clamp.(0.65 .* (Sl * ra.history[1].gamma_max), P.GAMMA_FLOOR, 1.0))
    ma = P.eql_strain_map(md, col, cof, sp, fc, sa; Rgamma=0.65, weight=w, taper=tp, average=:length, avg_length=1.5)
    g97["avg_gamma_rel"] = maximum(abs.(ma.gmax .- ra.history[2].gamma_max)) / maximum(ra.history[2].gamma_max)
    g97["avg_GG"] = maximum(abs.(ma.GG .- ra.history[2].GG)); g97["avg_xi"] = maximum(abs.(ma.xi .- ra.history[2].xi))
    @test g97["avg_gamma_rel"] < 1e-10 && g97["avg_GG"] < 1e-12 && g97["avg_xi"] < 1e-12
    # the returned log strain of the map is the averaged one
    @test maximum(abs.(ma.s .- log.(clamp.(0.65 .* (Sl * ma.gmax), P.GAMMA_FLOOR, 1.0)))) < 1e-12
end
save_result("g97_strain_map_jacobian", g97)
