# Time-domain mode (A4): the same element matrices K, C, M integrated with the HHT-alpha method in the
# Abaqus/Standard form
#     M a_{n+1} + (1+a)(C v_{n+1} + K u_{n+1}) - a(C v_n + K u_n) = (1+a) F_{n+1} - a F_n,
#     beta = (1-a)^2/4, gamma = 1/2 - a   (a = 0: Newmark average acceleration / trapezoidal rule),
# ramped harmonic DRM loading and harmonic extraction by Fourier over the last cycles.
# Also the exact steady state of the time-discrete recurrence (discrete transfer function), which is what a
# fixed-step transient run converges to; it differs from the frequency-domain solution only by O((w dt)^2).

"HHT parameters (Abaqus convention, -1/3 <= a <= 0)."
function hht(alpha=0.0)
    -1/3 <= alpha <= 0 || throw(ArgumentError("HHT alpha must lie in [-1/3,0]"))
    (alpha=alpha, beta=(1 - alpha)^2 / 4, gamma=0.5 - alpha)
end

"Quintic smooth ramp r(t) on [0, Tr] (C2: r, r', r'' continuous; r(0)=r'(0)=r''(0)=0, r(Tr)=1, r'(Tr)=r''(Tr)=0)."
function ramp(t, Tr)
    t <= 0 && return (0.0, 0.0, 0.0)
    t >= Tr && return (1.0, 0.0, 0.0)
    z = t / Tr
    (10z^3 - 15z^4 + 6z^5, (30z^2 - 60z^3 + 30z^4) / Tr, (60z - 180z^2 + 120z^3) / Tr^2)
end

"""
Effective-frequency multipliers of the time-discrete steady state for u_n = z exp(-i w n dt):
the recurrence reduces to [K + sv C + sa M] z = F_w with F_w the (weighted) load amplitude.
`load_weighting=:hht` assumes loads weighted as (1+a)F_{n+1} - a F_n (Abaqus theory manual form);
`:end` assumes loads applied at t_{n+1} only. Returns (sv, sa, fload) with F_w = fload * F.
Continuous limit: sv -> -i w, sa -> -w^2, fload -> 1.
"""
function discrete_multipliers(omega, dt; alpha=0.0, beta=(1 - alpha)^2 / 4, gamma=0.5 - alpha, load_weighting=:hht)
    lam = cis(-omega * dt)
    c1 = dt * ((1 - gamma) + gamma * lam) / (lam - 1)          # v = c1 a
    a_over_z = (lam - 1) / (dt * c1 + dt^2 * ((0.5 - beta) + beta * lam))
    v_over_z = c1 * a_over_z
    wfac = (1 + alpha) * lam - alpha                           # weight of the internal force
    sa = a_over_z * lam / wfac
    sv = v_over_z
    fload = load_weighting === :hht ? 1.0 + 0im : lam / wfac
    (sv=sv, sa=sa, fload=fload)
end

"Steady-state dynamic matrix: frequency domain (dt = nothing) or exact time-discrete (dt given)."
function steady_matrix(K, C, M, omega; dt=nothing, alpha=0.0, beta=(1 - alpha)^2 / 4, gamma=0.5 - alpha, load_weighting=:hht)
    if dt === nothing
        return K .- (im * omega) .* C .- omega^2 .* M, 1.0 + 0im
    end
    d = discrete_multipliers(omega, dt; alpha=alpha, beta=beta, gamma=gamma, load_weighting=load_weighting)
    K .+ d.sv .* C .+ d.sa .* M, d.fload
end

"""
DRM effective-force amplitudes for a ramped incident field u0(t) = Re[r(t) u^ exp(-i w t)]:
  f(t) = Re{ exp(-i w t) [ r F0 + r' F1 + r'' F2 ] },
  F0 = s (K - i w C - w^2 M) u^,  F1 = s (C - 2 i w M) u^,  F2 = s M u^   (s = -1 on b rows, +1 on e rows).
With `steady=(sv, sa)` the F0 term uses the time-discrete operator K + sv C + sa M instead (time-consistent DRM:
the discrete steady interior field then equals the sampled incident field exactly).
"""
function drm_force_td(mesh::Mesh, dm::DofMap, mats, omega, inc; ps=1.0, nq=3, steady=nothing)
    Nn = size(mesh.X, 2)
    inint = falses(Nn)
    for e in axes(mesh.E, 2)
        mesh.region[e] === :interior && (inint[mesh.E[:, e]] .= true)
    end
    F0 = zeros(ComplexF64, dm.n); F1 = zeros(ComplexF64, dm.n); F2 = zeros(ComplexF64, dm.n)
    layer_nodes = unique(vec(mesh.E[:, mesh.region.==:layer]))
    u0 = zeros(ComplexF64, dm.n)
    nodal_incident!(u0, mesh, dm, layer_nodes, inc; ps=ps)
    for e in axes(mesh.E, 2)
        mesh.region[e] === :layer || continue
        nodes = mesh.E[:, e]
        m = mats[mesh.mat[e]]
        K, C, M = element_KCM(mesh.X[:, nodes], m; ps=ps, nq=nq)
        S0 = steady === nothing ? K .- (im * omega) .* C .- omega^2 .* M : K .+ steady.sv .* C .+ steady.sa .* M
        S1 = C .- (2im * omega) .* M
        d = elemdofs(dm, nodes, m)
        nl = Int[]
        for k in nodes; push!(nl, k, k); end
        if isbiot(m)
            for k in nodes; push!(nl, k, k); end
            haspdofs(m) && append!(nl, nodes[1:4])
        end
        isbd = [inint[k] for k in nl]
        ib = findall(isbd); ie = findall(.!isbd)
        (isempty(ib) || isempty(ie)) && continue
        for (S, F) in ((S0, F0), (S1, F1), (M, F2))
            fb = -S[ib, ie] * u0[d[ie]]
            fe = S[ie, ib] * u0[d[ib]]
            for (j, i) in enumerate(ib); F[d[i]] += fb[j]; end
            for (j, i) in enumerate(ie); F[d[i]] += fe[j]; end
        end
    end
    F0, F1, F2, inint
end

"""
    integrate_hht(K, C, M, T, F0, F1, F2; omega, dt, nsteps, Tr, alpha=0, record)

Integrate the constrained system x = T y (homogeneous constraints) from rest under
f(t) = Re{e^{-i w t}[r F0 + r' F1 + r'' F2]} (r: quintic ramp over Tr). `record` = raw dof indices
stored at every step. Returns times and the recorded histories (nsteps+1 x length(record)).
"""
function integrate_hht(K, C, M, T, F0, F1, F2; omega, dt, nsteps, Tr, alpha=0.0, beta=(1 - alpha)^2 / 4,
                       gamma=0.5 - alpha, record::Vector{Int}, load_weighting=:hht, verbose=false)
    hht(alpha)
    dt > 0 && nsteps >= 1 && Tr >= 0 || throw(ArgumentError("invalid time grid/ramp"))
    beta > 0 && gamma >= 0 || throw(ArgumentError("invalid Newmark parameters"))
    load_weighting in (:hht,:end) || throw(ArgumentError("unknown load weighting"))
    Tt = sparse(transpose(T))
    Kr = Tt * K * T; Cr = Tt * C * T; Mr = Tt * M * T
    G0 = Tt * F0; G1 = Tt * F1; G2 = Tt * F2
    n = size(Kr, 1)
    Keff = Mr ./ (beta * dt^2) .+ ((1 + alpha) * gamma / (beta * dt)) .* Cr .+ (1 + alpha) .* Kr
    t0 = time()
    F = lu(Keff)
    force(t) = (r = ramp(t, Tr); e = cis(-omega * t); real.(e .* (r[1] .* G0 .+ r[2] .* G1 .+ r[3] .* G2)))
    u = zeros(n); v = zeros(n); a = zeros(n)
    Trec = T[record, :]
    H = zeros(nsteps + 1, length(record))
    H[1, :] .= Trec * u
    fn = force(0.0)
    for s in 1:nsteps
        t1 = s * dt
        f1 = force(t1)
        ut = u .+ dt .* v .+ (dt^2 * (0.5 - beta)) .* a
        vt = v .+ (dt * (1 - gamma)) .* a
        rhs = load_weighting === :hht ? (1 + alpha) .* f1 .- alpha .* fn : f1
        rhs = rhs .+ Mr * (ut ./ (beta * dt^2)) .- (1 + alpha) .* (Cr * (vt .- (gamma / (beta * dt)) .* ut)) .+
              alpha .* (Cr * v .+ Kr * u)
        unew = F \ rhs
        anew = (unew .- ut) ./ (beta * dt^2)
        vnew = vt .+ (gamma * dt) .* anew
        u, v, a, fn = unew, vnew, anew, f1
        H[s+1, :] .= Trec * u
    end
    verbose && @printf("  HHT: %d reduced dofs, %d steps, %.1f s\n", n, nsteps, time() - t0)
    collect(0:nsteps) .* dt, H
end

"Complex harmonic amplitude z (u = Re[z e^{-i w t}]) from samples over the last `ncyc` periods (integer
number of samples per period required: dt = T/nper)."
function harmonic_extract(times, H, omega; ncyc, nper)
    N = ncyc * nper
    idx = length(times)-N+1:length(times)       # N samples: rectangle rule over whole periods (exact)
    ph = cis.(omega .* times[idx])
    (2 / N) .* vec(sum(H[idx, :] .* ph; dims=1))
end
