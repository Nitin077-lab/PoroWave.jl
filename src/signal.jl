# Frequency superposition of time histories (earthquake / pulse input of the linear frequency-domain model).
#
# Conventions. PoroWave harmonic fields are u(t) = Re[z e^{-i w t}]. A real record x_n = x(n dt), n = 0..N-1 (zero
# padded to N = 2^m samples, window T = N dt), has the DFT X_k = sum_n x_n e^{-2 pi i k n/N}, so that
#     x_n = (1/N) [X_0 + 2 Re sum_{k=1}^{N/2-1} X_k e^{+i w_k t_n} + X_{N/2} (-1)^n],    w_k = 2 pi k/T,
# i.e. the harmonic of bin k has the PoroWave amplitude z_k = (2/N) conj(X_k). A linear output with transfer
# function H(w) (output amplitude per unit input amplitude, PoroWave convention) therefore has the bins
#     Y_k = conj(H(w_k)) X_k ,
# and y_n is obtained by the inverse DFT with Hermitian completion. The DC bin is set to zero (zero-mean input).
# Input/output kinds: the transfer functions of the solver are per unit DISPLACEMENT of the control quantity; an
# acceleration record a is converted by u_z = a_z/(-w^2), a velocity record by u_z = v_z/(-i w); an output derivative
# of order d multiplies by (-i w)^d (velocity d = 1, acceleration d = 2).
# Zero padding: the response is computed on the periodic window T; padding to N >= pad * length(record) keeps the
# response of the damped model from wrapping onto the start of the record (checked by doubling N).

"In-place radix-2 FFT: sign = -1 gives X_k = sum_n x_n e^{-2 pi i kn/N}; sign = +1 the unnormalized inverse."
function fft2!(x::AbstractVector{ComplexF64}, sign::Int=-1)
    n = length(x)
    n >= 1 && ispow2(n) || throw(ArgumentError("FFT length must be a power of two"))
    sign in (-1, 1) || throw(ArgumentError("sign must be -1 or +1"))
    j = 1
    @inbounds for i in 1:n
        if i < j
            x[i], x[j] = x[j], x[i]
        end
        m = n >> 1
        while m >= 1 && j > m
            j -= m; m >>= 1
        end
        j += m
    end
    tw = [cispi(2sign * k / n) for k in 0:max(n ÷ 2 - 1, 0)]
    len = 2
    @inbounds while len <= n
        half = len >> 1; stride = n ÷ len
        for s in 1:len:n
            for k in 0:half-1
                a = x[s+k]; b = x[s+k+half] * tw[k*stride+1]
                x[s+k] = a + b; x[s+k+half] = a - b
            end
        end
        len <<= 1
    end
    x
end

"One-sided spectrum of a zero-padded real record: bins k = 0..N/2 at f_k = k/(N dt)."
struct RecordSpectrum
    dt::Float64
    N::Int
    nt::Int                 # samples of the original record
    f::Vector{Float64}
    X::Vector{ComplexF64}
end

"""
    record_spectrum(x, dt; pad=2.0, N=nothing)

Zero-pads the real record `x` (sampled at `dt`, first sample at t = 0) to N = nextpow(2, pad*length(x)) samples
(or the given power of two N) and returns its one-sided DFT.
"""
function record_spectrum(x::AbstractVector{<:Real}, dt::Real; pad::Real=2.0, N=nothing)
    isfinite(dt) && dt > 0 || throw(ArgumentError("dt must be positive"))
    all(isfinite, x) || throw(ArgumentError("Record must be finite"))
    N === nothing && (N = nextpow(2, ceil(Int, pad * length(x))))
    ispow2(N) && N >= length(x) || throw(ArgumentError("N must be a power of two >= the record length"))
    y = zeros(ComplexF64, N); y[1:length(x)] .= x
    fft2!(y, -1)
    RecordSpectrum(Float64(dt), N, length(x), collect(0:N÷2) ./ (N * dt), y[1:N÷2+1])
end

"Real series of length N from one-sided bins Y (k = 0..N/2) by Hermitian completion and the inverse DFT."
function inverse_real(Y::AbstractVector{<:Complex}, N::Int)
    length(Y) == N ÷ 2 + 1 || throw(ArgumentError("Expected N/2+1 one-sided bins"))
    z = zeros(ComplexF64, N); z[1:N÷2+1] .= Y
    z[1] = real(z[1]); z[N÷2+1] = real(z[N÷2+1])
    for k in 1:N÷2-1
        z[N-k+1] = conj(Y[k+1])
    end
    fft2!(z, +1)
    real.(z) ./ N
end

"Cosine band taper: 0 below hp[1], rising to 1 at hp[2], 1 up to lp[1], falling to 0 at lp[2]."
function band_taper(f::Real; hp=(0.0, 0.0), lp=(Inf, Inf))
    hp[1] <= hp[2] && lp[1] <= lp[2] && hp[2] <= lp[1] || throw(ArgumentError("Invalid taper corners"))
    f < hp[1] && return 0.0
    f >= lp[2] && return 0.0
    f < hp[2] && return 0.5 - 0.5cospi((f - hp[1]) / (hp[2] - hp[1]))
    f > lp[1] && return 0.5 + 0.5cospi((f - lp[1]) / (lp[2] - lp[1]))
    1.0
end

"Factor c with (control displacement amplitude) = (record amplitude)/c for a record of kind `kind`."
function input_factor(kind::Symbol, w)
    kind === :displacement ? 1.0 + 0im : kind === :velocity ? -im * w : kind === :acceleration ? complex(-w^2) :
        throw(ArgumentError("Input kind must be displacement, velocity or acceleration"))
end

"""
    synthesize(H, spec; input=:displacement, derivative=0, taper=f->1.0)

Time histories (N x nout) of outputs with transfer functions H (nbins x nout, PoroWave convention, per unit control
displacement) at the one-sided bins of `spec` (row k+1 = bin k; rows with zero taper are ignored), for a record of
kind `input`. `derivative` = 1/2 returns velocity/acceleration-type outputs (multiplication by (-i w)^d).
"""
function synthesize(H::AbstractMatrix{<:Complex}, spec::RecordSpectrum; input::Symbol=:displacement, derivative::Int=0,
                    taper=f -> 1.0)
    size(H, 1) == length(spec.f) || throw(ArgumentError("H must have one row per one-sided bin"))
    derivative >= 0 || throw(ArgumentError("derivative must be nonnegative"))
    nb = length(spec.f); N = spec.N
    out = zeros(N, size(H, 2))
    gain = zeros(ComplexF64, nb)
    for k in 2:nb
        w = 2pi * spec.f[k]; t = taper(spec.f[k])
        t == 0 && continue
        gain[k] = t * (-im * w)^derivative / input_factor(input, w)
    end
    Y = zeros(ComplexF64, nb)
    for j in axes(H, 2)
        for k in 1:nb
            Y[k] = gain[k] == 0 ? 0im : conj(H[k, j] * gain[k]) * spec.X[k]
        end
        out[:, j] .= inverse_real(Y, N)
    end
    out
end

"Natural cubic spline through (xc, yc) (complex values, xc ascending) evaluated at x; outside [xc[1], xc[end]] -> 0."
function cubic_spline(xc::AbstractVector{<:Real}, yc::AbstractVector, x::AbstractVector{<:Real})
    n = length(xc)
    n >= 3 && length(yc) == n && issorted(xc) && allunique(xc) || throw(ArgumentError("Spline needs >= 3 ascending knots"))
    h = diff(xc)
    # second derivatives: tridiagonal system (natural end conditions)
    dl = h[2:end-1]; du = h[2:end-1]; d = [2(h[i] + h[i+1]) for i in 1:n-2]
    r = [6 * ((yc[i+2] - yc[i+1]) / h[i+1] - (yc[i+1] - yc[i]) / h[i]) for i in 1:n-2]
    m2 = zeros(ComplexF64, n)
    n > 3 ? (m2[2:end-1] .= Tridiagonal(dl, d, du) \ r) : (m2[2] = r[1] / d[1])
    y = zeros(ComplexF64, length(x))
    for (j, xx) in enumerate(x)
        (xx < xc[1] || xx > xc[end]) && continue
        i = clamp(searchsortedlast(xc, xx), 1, n - 1)
        a = (xc[i+1] - xx) / h[i]; b = (xx - xc[i]) / h[i]
        y[j] = a * yc[i] + b * yc[i+1] + ((a^3 - a) * m2[i] + (b^3 - b) * m2[i+1]) * h[i]^2 / 6
    end
    y
end

"Interpolate complex transfer functions (rows = coarse frequencies fc) to the one-sided bins of `spec`."
function interpolate_tf(fc::AbstractVector{<:Real}, Hc::AbstractMatrix, spec::RecordSpectrum)
    H = zeros(ComplexF64, length(spec.f), size(Hc, 2))
    for j in axes(Hc, 2)
        H[:, j] .= cubic_spline(fc, view(Hc, :, j), spec.f)
    end
    H
end

"Ricker wavelet r(t) = (1 - 2 a^2) exp(-a^2), a = pi fc (t - t0)."
ricker(t, fc, t0) = (a = pi * fc * (t - t0); (1 - 2a^2) * exp(-a^2))

"Peak absolute value and its time of each column of a history matrix (times t)."
function peaks(Y::AbstractMatrix, t)
    [(peak=maximum(abs, view(Y, :, j)), time=t[argmax(abs.(view(Y, :, j)))]) for j in axes(Y, 2)]
end
