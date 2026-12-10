# Exact opening boundaries of general shape: closed, counter-clockwise, tangent-continuous chains of straight
# lines, circular arcs and elliptical arcs. Provides arc-length evaluation, uniform normal offsets (lining
# thickness), closest-point projection and the curvature jumps of the chain. All lengths SI.
#
# Convention: the opening lies to the left of the tangent t; the outward normal n = (t_y, -t_x) points into the
# ground. An offset d places a point at C(s) + d n(s): d < 0 inside the lining, d > 0 in the ground. The
# curvature kappa is positive for a convex boundary; offset curves have curvature kappa/(1 + kappa d).

struct WallPiece
    kind::Symbol                 # :line, :arc, :ellipse
    c::NTuple{2,Float64}         # line: start point; arc / ellipse: centre
    a::Float64                   # line: direction angle; arc: radius; ellipse: semi-axis along x
    b::Float64                   # ellipse: semi-axis along y; otherwise NaN
    t0::Float64                  # arc: start angle; ellipse: start parameter
    dt::Float64                  # arc: angle span (> 0, counter-clockwise); ellipse: parameter span (> 0); line: length
    len::Float64
    knots::Vector{Float64}       # ellipse: cumulative arc length at uniform parameter knots
end

const WALL_GP, WALL_GW = gauss1d(16)
const ELLIPSE_PANELS = 256

ellipse_speed(a, b, phi) = sqrt((a * sin(phi))^2 + (b * cos(phi))^2)
function ellipse_arc(a, b, lo, hi)
    s = 0.0
    for (z, w) in zip(WALL_GP, WALL_GW)
        s += w * (hi - lo) / 2 * ellipse_speed(a, b, (lo + hi) / 2 + (hi - lo) * z / 2)
    end
    s
end

line_piece(p, q) = (L = hypot(q[1] - p[1], q[2] - p[2]); L > 0 || throw(ArgumentError("Degenerate wall line"));
    WallPiece(:line, (Float64(p[1]), Float64(p[2])), atan(q[2] - p[2], q[1] - p[1]), NaN, 0.0, L, L, Float64[]))
function arc_piece(c, r, t0, dt)
    r > 0 && dt > 0 || throw(ArgumentError("Wall arcs must be convex and counter-clockwise"))
    WallPiece(:arc, (Float64(c[1]), Float64(c[2])), Float64(r), NaN, Float64(t0), Float64(dt), r * dt, Float64[])
end
function ellipse_piece(c, a, b, t0, dt)
    a > 0 && b > 0 && dt > 0 || throw(ArgumentError("Invalid elliptical wall arc"))
    knots = zeros(ELLIPSE_PANELS + 1)
    for k in 1:ELLIPSE_PANELS
        lo = t0 + dt * (k - 1) / ELLIPSE_PANELS; hi = t0 + dt * k / ELLIPSE_PANELS
        knots[k+1] = knots[k] + ellipse_arc(a, b, lo, hi)
    end
    WallPiece(:ellipse, (Float64(c[1]), Float64(c[2])), Float64(a), Float64(b), Float64(t0), Float64(dt), knots[end], knots)
end

"Ellipse parameter at local arc length sigma (Newton inside the panel, machine precision)."
function ellipse_parameter(p::WallPiece, sigma)
    sigma <= 0 && return p.t0
    sigma >= p.len && return p.t0 + p.dt
    k = clamp(searchsortedlast(p.knots, sigma), 1, ELLIPSE_PANELS)
    lo = p.t0 + p.dt * (k - 1) / ELLIPSE_PANELS; hi = p.t0 + p.dt * k / ELLIPSE_PANELS
    phi = lo + (hi - lo) * (sigma - p.knots[k]) / (p.knots[k+1] - p.knots[k])
    for _ in 1:50
        f = p.knots[k] + ellipse_arc(p.a, p.b, lo, phi) - sigma
        step = f / ellipse_speed(p.a, p.b, phi); phi -= step
        abs(step) <= 1e-15 * max(1.0, abs(phi)) && break
    end
    phi
end
"Local arc length of an ellipse parameter."
function ellipse_length_at(p::WallPiece, phi)
    phi <= p.t0 && return 0.0
    phi >= p.t0 + p.dt && return p.len
    u = (phi - p.t0) / p.dt * ELLIPSE_PANELS; k = clamp(floor(Int, u) + 1, 1, ELLIPSE_PANELS)
    p.knots[k] + ellipse_arc(p.a, p.b, p.t0 + p.dt * (k - 1) / ELLIPSE_PANELS, phi)
end

"Point, unit tangent, curvature and tangent angle of a piece at local arc length sigma."
function piece_eval(p::WallPiece, sigma)
    if p.kind === :line
        t = (cos(p.a), sin(p.a)); return (p.c[1] + sigma * t[1], p.c[2] + sigma * t[2]), t, 0.0
    elseif p.kind === :arc
        th = p.t0 + sigma / p.a
        return (p.c[1] + p.a * cos(th), p.c[2] + p.a * sin(th)), (-sin(th), cos(th)), 1 / p.a
    end
    phi = ellipse_parameter(p, sigma); v = ellipse_speed(p.a, p.b, phi)
    (p.c[1] + p.a * cos(phi), p.c[2] + p.b * sin(phi)), (-p.a * sin(phi) / v, p.b * cos(phi) / v), p.a * p.b / v^3
end

"""
    WallPath(pieces; shape, params, center)

Closed counter-clockwise chain of `WallPiece`s. Construction checks closure and tangent continuity to 1e-10
(relative to the size); joins where the curvature changes are recorded in `joins` (global arc length, curvature
before and after). `center` is the reference point used for chord directions (area centroid).
"""
struct WallPath
    pieces::Vector{WallPiece}
    start::Vector{Float64}       # global arc length at the start of each piece
    L::Float64
    shape::Symbol
    params::NamedTuple
    joins::Vector{NamedTuple}
    center::NTuple{2,Float64}
    area::Float64
end

function WallPath(pieces::Vector{WallPiece}; shape::Symbol, params::NamedTuple=(;))
    isempty(pieces) && throw(ArgumentError("Empty wall path"))
    start = cumsum(vcat(0.0, [p.len for p in pieces]))[1:end-1]; L = sum(p.len for p in pieces)
    scale = L / (2pi); joins = NamedTuple[]
    for (i, p) in enumerate(pieces)
        q = pieces[mod1(i + 1, length(pieces))]
        xa, ta, ka = piece_eval(p, p.len); xb, tb, kb = piece_eval(q, 0.0)
        hypot(xa[1] - xb[1], xa[2] - xb[2]) <= 1e-10 * scale || throw(ArgumentError("Wall path is not closed between pieces $i and $(mod1(i+1,length(pieces)))"))
        abs(ta[1] * tb[2] - ta[2] * tb[1]) <= 1e-9 && ta[1] * tb[1] + ta[2] * tb[2] > 0 || throw(ArgumentError("Wall path is not tangent-continuous between pieces $i and $(mod1(i+1,length(pieces)))"))
        abs(ka - kb) > 1e-12 * max(abs(ka), abs(kb), 1 / scale) && push!(joins, (; s=mod(start[i] + p.len, L), kappa_before=ka, kappa_after=kb, piece_before=i, piece_after=mod1(i + 1, length(pieces))))
    end
    # Area and centroid by Green's theorem (exact Gauss quadrature per piece).
    A = 0.0; Sx = 0.0; Sy = 0.0
    for p in pieces, k in 1:32, (z, w) in zip(WALL_GP, WALL_GW)
        sigma = p.len * (k - 1 + (1 + z) / 2) / 32; x, t, _ = piece_eval(p, sigma); ds = w * p.len / 64
        A += (x[1] * t[2] - x[2] * t[1]) / 2 * ds
        Sx += x[1]^2 * t[2] / 2 * ds; Sy -= x[2]^2 * t[1] / 2 * ds
    end
    A > 0 || throw(ArgumentError("Wall path must be counter-clockwise"))
    WallPath(pieces, start, L, shape, params, joins, (Sx / A, Sy / A), A)
end

"Piece index and local arc length of global arc length s. side=:after (default) or :before at a join."
function path_locate(path::WallPath, s; side=:after)
    s = mod(s, path.L); n = length(path.pieces)
    i = clamp(searchsortedlast(path.start, s), 1, n)
    sigma = s - path.start[i]
    if side === :before && sigma <= 1e-14 * path.L
        i = mod1(i - 1, n); sigma = path.pieces[i].len
    end
    i, sigma
end

"""
    path_eval(path, s; d=0, side=:after) -> (; x, n, t, kappa, piece)

Point at global arc length s of the wall, offset by d along the outward normal; tangent t, normal n and the
curvature of the offset curve. `side` selects the one-sided curvature at a join.
"""
function path_eval(path::WallPath, s; d=0.0, side=:after)
    i, sigma = path_locate(path, s; side)
    x, t, k = piece_eval(path.pieces[i], sigma); n = (t[2], -t[1])
    1 + k * d > 0 || throw(ArgumentError("Offset $d exceeds the radius of curvature of the wall"))
    (; x=[x[1] + d * n[1], x[2] + d * n[2]], n=[n[1], n[2]], t=[t[1], t[2]], kappa=k / (1 + k * d), piece=i)
end

"Total tangent turning angle from s = 0 to s (exact per piece; every piece turns by less than pi)."
function path_turning(path::WallPath, s)
    s = mod(s, path.L); total = 0.0
    for (i, p) in enumerate(path.pieces)
        sigma = clamp(s - path.start[i], 0.0, p.len)
        if p.kind === :arc
            total += sigma / p.a
        elseif p.kind === :ellipse
            _, t0, _ = piece_eval(p, 0.0); _, t1, _ = piece_eval(p, sigma)
            total += rem2pi(atan(t1[2], t1[1]) - atan(t0[2], t0[1]), RoundNearest)
        end
        s < path.start[i] + p.len && break
    end
    total
end

"Arc length along the offset curve d (e.g. the lining mid-surface d = -t/2) up to wall arc length s."
offset_arclength(path::WallPath, s; d) = mod(s, path.L) + d * path_turning(path, s)

"Closest wall point of a piece: (local arc length, squared distance)."
function piece_project(p::WallPiece, x)
    if p.kind === :line
        t = (cos(p.a), sin(p.a)); sigma = clamp((x[1] - p.c[1]) * t[1] + (x[2] - p.c[2]) * t[2], 0.0, p.len)
    elseif p.kind === :arc
        th = atan(x[2] - p.c[2], x[1] - p.c[1]); u = mod(th - p.t0, 2pi)
        sigma = u <= p.dt ? u * p.a : (u - p.dt < 2pi - u ? p.len : 0.0)
    else
        # Newton on the parameter for the foot point, started from the scaled polar angle.
        phi = atan((x[2] - p.c[2]) / p.b, (x[1] - p.c[1]) / p.a)
        phi = p.t0 + mod(phi - p.t0, 2pi)
        for _ in 1:60
            ex = p.c[1] + p.a * cos(phi) - x[1]; ey = p.c[2] + p.b * sin(phi) - x[2]
            g = -ex * p.a * sin(phi) + ey * p.b * cos(phi)
            h = (p.a * sin(phi))^2 + (p.b * cos(phi))^2 - ex * p.a * cos(phi) - ey * p.b * sin(phi)
            step = g / (h > 0 ? h : ellipse_speed(p.a, p.b, phi)^2); phi -= step
            abs(step) < 1e-15 && break
        end
        u = mod(phi - p.t0, 2pi)
        phi = u <= p.dt ? p.t0 + u : (u - p.dt < 2pi - u ? p.t0 + p.dt : p.t0)
        sigma = ellipse_length_at(p, phi)
    end
    y, _, _ = piece_eval(p, sigma)
    sigma, (y[1] - x[1])^2 + (y[2] - x[2])^2
end

"""
    path_project(path, x) -> (; s, d, piece)

Closest-point projection of x onto the wall: global arc length s and signed normal offset d (d < 0 on the
opening side). Unique for |d| below the smallest radius of curvature.
"""
function path_project(path::WallPath, x)
    best = (Inf, 0, 0.0)
    for (i, p) in enumerate(path.pieces)
        sigma, d2 = piece_project(p, x)
        d2 < best[1] && (best = (d2, i, sigma))
    end
    _, i, sigma = best
    y, t, _ = piece_eval(path.pieces[i], sigma); n = (t[2], -t[1])
    (; s=mod(path.start[i] + sigma, path.L), d=(x[1] - y[1]) * n[1] + (x[2] - y[2]) * n[2], piece=i)
end

"Smallest radius of curvature of the convex pieces (Inf for a polygon)."
function path_min_radius(path::WallPath)
    r = Inf
    for p in path.pieces
        p.kind === :arc && (r = min(r, p.a))
        p.kind === :ellipse && (r = min(r, min(p.a, p.b)^2 / max(p.a, p.b)))
    end
    r
end

# ------------------------------------------------------------------ shape constructors

circle_path(c, R) = WallPath([arc_piece(c, R, 0.0, pi / 2), arc_piece(c, R, pi / 2, pi / 2), arc_piece(c, R, pi, pi / 2), arc_piece(c, R, 3pi / 2, pi / 2)];
    shape=:circle, params=(; R=Float64(R)))

"Ellipse with semi-axes a (x) and b (y), four quarter arcs starting at (a, 0)."
ellipse_path(c, a, b) = WallPath([ellipse_piece(c, a, b, k * pi / 2, pi / 2) for k in 0:3]; shape=:ellipse, params=(; a=Float64(a), b=Float64(b)))

"""
Rectangle of half-width a and half-height b with corner fillets of radius rf (tangent-continuous; the curvature
jumps from 0 to 1/rf at the eight joins). Starts at the middle of the right side.
"""
function rounded_rectangle_path(c, a, b, rf)
    0 < rf < min(a, b) || throw(ArgumentError("Fillet radius must lie in (0, min(a, b))"))
    cx, cy = c; p = WallPiece[]
    push!(p, line_piece((cx + a, cy), (cx + a, cy + b - rf)))
    push!(p, arc_piece((cx + a - rf, cy + b - rf), rf, 0.0, pi / 2))
    push!(p, line_piece((cx + a - rf, cy + b), (cx - a + rf, cy + b)))
    push!(p, arc_piece((cx - a + rf, cy + b - rf), rf, pi / 2, pi / 2))
    push!(p, line_piece((cx - a, cy + b - rf), (cx - a, cy - b + rf)))
    push!(p, arc_piece((cx - a + rf, cy - b + rf), rf, pi, pi / 2))
    push!(p, line_piece((cx - a + rf, cy - b), (cx + a - rf, cy - b)))
    push!(p, arc_piece((cx + a - rf, cy - b + rf), rf, 3pi / 2, pi / 2))
    push!(p, line_piece((cx + a, cy - b + rf), (cx + a, cy)))
    WallPath(p; shape=:rounded_rectangle, params=(; a=Float64(a), b=Float64(b), rf=Float64(rf)))
end

"""
    horseshoe_path(c, r; depth, Ri, rc, Rw=Inf)

Horseshoe opening: semicircular crown of radius r about c (springline y = c_y), side walls (straight, or arcs of
radius Rw tangent to the crown at the springline), corner fillets of radius rc and an invert arc of radius Ri whose
lowest point lies at y = c_y - depth. Every join is tangent-continuous; the curvature jumps at all of them.
Starts at the right springline.
"""
function horseshoe_path(c, r; depth, Ri, rc, Rw=Inf)
    cx, cy = Float64.(c)
    r > 0 && depth > 0 && Ri > r && 0 < rc < r && (isinf(Rw) || Rw > r) || throw(ArgumentError("Invalid horseshoe proportions"))
    ci = (0.0, -depth + Ri)                                   # invert centre (local)
    if isinf(Rw)
        # Fillet centre (r - rc, yf): tangent to the wall x = r and internally to the invert circle.
        h2 = (Ri - rc)^2 - (r - rc)^2; h2 > 0 || throw(ArgumentError("Invert radius too small for the width"))
        cf = (r - rc, ci[2] - sqrt(h2)); cf[2] < 0 || throw(ArgumentError("Horseshoe has no side wall (yf >= 0)"))
        wall_end = (r, cf[2])
    else
        # Right wall arc centre (r - Rw, 0); fillet centre at distance Rw - rc from it and Ri - rc from the invert centre.
        cw = (r - Rw, 0.0); d = hypot(cw[1] - ci[1], cw[2] - ci[2]); r1 = Rw - rc; r2 = Ri - rc
        a = (r1^2 - r2^2 + d^2) / (2d); hh = r1^2 - a^2; hh > 0 || throw(ArgumentError("Side-wall and invert arcs do not admit the fillet"))
        ex = ((ci[1] - cw[1]) / d, (ci[2] - cw[2]) / d); px = (cw[1] + a * ex[1], cw[2] + a * ex[2])
        cands = [(px[1] + sqrt(hh) * ex[2], px[2] - sqrt(hh) * ex[1]), (px[1] - sqrt(hh) * ex[2], px[2] + sqrt(hh) * ex[1])]
        cf = cands[argmax([q[1] for q in cands])]; cf[2] < 0 || throw(ArgumentError("Horseshoe fillet lies above the springline"))
        u = ((cf[1] - cw[1]) / r1, (cf[2] - cw[2]) / r1); wall_end = (cw[1] + Rw * u[1], cw[2] + Rw * u[2])
    end
    ui = ((cf[1] - ci[1]) / (Ri - rc), (cf[2] - ci[2]) / (Ri - rc))   # invert-fillet tangency direction (right)
    beta = atan(ui[2], ui[1])                                         # in (-pi/2, 0)
    gw = atan(wall_end[2] - cf[2], wall_end[1] - cf[1])               # fillet angle at the wall tangency
    L(x, y) = (cx + x, cy + y)
    p = WallPiece[]
    push!(p, arc_piece(L(0.0, 0.0), r, 0.0, pi))                      # crown, right to left springline
    if isinf(Rw)
        push!(p, line_piece(L(-r, 0.0), L(-r, cf[2])))
    else
        cwl = (-(r - Rw), 0.0); push!(p, arc_piece(L(cwl...), Rw, pi, mod(atan(wall_end[2], -wall_end[1] - cwl[1]) - pi, 2pi)))
    end
    gl = pi - gw; bl = pi - beta                                       # mirrored angles (left side)
    push!(p, arc_piece(L(-cf[1], cf[2]), rc, gl, mod(bl - gl, 2pi)))
    push!(p, arc_piece(L(ci...), Ri, bl, mod(beta - bl, 2pi)))
    push!(p, arc_piece(L(cf...), rc, mod(beta, 2pi), mod(gw - beta, 2pi)))
    if isinf(Rw)
        push!(p, line_piece(L(r, cf[2]), L(r, 0.0)))
    else
        cw = (r - Rw, 0.0); a0 = atan(wall_end[2] - cw[2], wall_end[1] - cw[1]); push!(p, arc_piece(L(cw...), Rw, mod(a0, 2pi), mod(-a0, 2pi)))
    end
    WallPath(p; shape=:horseshoe, params=(; r=Float64(r), depth=Float64(depth), Ri=Float64(Ri), rc=Float64(rc), Rw=Float64(Rw)))
end

"Exact wall path of a parsed opening specification (opening_spec)."
function opening_path(o)
    o.shape === :circle && return circle_path(o.center, o.R)
    o.shape === :ellipse && return ellipse_path(o.center, o.R, o.R * o.aspect)
    o.shape === :rounded_rectangle && return rounded_rectangle_path(o.center, o.R, o.R * o.aspect, o.fillet)
    o.shape === :horseshoe && return horseshoe_path(o.center, o.R; o.profile...)
    throw(ArgumentError("No exact wall path for opening shape $(o.shape)"))
end
