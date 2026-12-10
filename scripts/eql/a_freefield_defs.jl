# Definitions shared by a_freefield.jl and a3_undrained.jl.
# Protocol A(a) and A(c) for the free field: Ricker SV pulse in the homogeneous saturated half-space.

const FC = 1.5; const T0 = 1.5; const TW = 20.48; const NW = 4096; const FMAX = 6.0
const PTS = [(0.0, 0.0), (0.0, -4.0), (0.0, -8.0)]

ricker_spectrum(N) = (dt = TW / NW; t = (0:N-1) .* dt; P.record_spectrum(ricker.(t, FC, T0), dt; N))
bins(spec) = [k for k in 2:length(spec.f) if spec.f[k] <= FMAX + 1e-12]

function ff_model(soil)
    kw = P.eq_mesh_kwargs(R=0.0, hmax=0.8, a=8.0, d=12.0, Lx=16.0, Ly=20.0, Lpml=16.0, Npml=16)
    P.fd_model(; soil, meshkw=kw, hydraulics=Dict(:surface => IMPERMEABLE), points=PTS)
end

"FE and analytical transfer functions at the observation nodes (per unit incident amplitude at y = 0)."
function ff_tf(md, soil, spec; mbe=P.DEFAULT_MAX_BACKWARD_ERROR, backend=P.FD_BACKEND[])
    nb = length(spec.f); np = length(md.pts)
    Hfe = zeros(ComplexF64, nb, np); Han = zeros(ComplexF64, nb, np)
    xy = [(md.mesh.X[1, k], md.mesh.X[2, k]) for k in md.pts]
    t0 = time()
    for k in bins(spec)
        w = 2pi * spec.f[k]
        inc = vertical_body(soil, w; kind=:SV, hydraulic=IMPERMEABLE)
        x = P.fd_solve(md, w, inc; max_backward_error=mbe, backend)
        Hfe[k, :] .= P.fd_observe(md, x, inc)
        Han[k, :] .= [P.field(inc, p...).U[1] for p in xy]
    end
    Hfe, Han, xy, time() - t0
end

closed_form(t, y, V) = ricker(t - y / V, FC, T0) + ricker(t + y / V, FC, T0)

function causality(Y, spec, xy, V)
    t = (0:spec.N-1) .* spec.dt
    [begin
        ta = T0 - 1.2 / FC - abs(xy[j][2]) / V
        idx = findall(<(ta), t)
        maximum(abs.(Y[idx, j])) / maximum(abs.(Y[:, j]))
     end for j in axes(Y, 2)]
end

