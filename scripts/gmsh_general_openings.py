#!/usr/bin/env python3
"""Gmsh Q9 meshes of one opening of general shape (circle, ellipse, rounded rectangle, horseshoe), lined or unlined.

usage: python3 gmsh_general_openings.py spec.json out.msh      (gmsh on PYTHONPATH, numpy)

Near field (structured, one column per wall element):
  * wall stations s_j by arc length: spacing h(s) = min(h_max, theta_e/kappa, h_jump + (g-1) dist_jump(s))/rho,
    with a node at every curvature jump and exact mirror symmetry of the shape;
  * lining of uniform thickness tl normal to the wall, Nl layers; ground band of thickness T_b along the wall
    normal with geometric layers from the first step dr0/rho;
  * all column nodes (corners, midsides, centres) are placed on the exact normal-offset map
    X(s, d) = C(s) + d n(s) after Gmsh's second-order step, so that radial element lines are wall normals and every
    layer edge is an exact offset curve.
Transition: dynamic domain - unstructured recombined quads between the band and the patch square, then the
structured DRM/PML box (as scripts/gmsh_capped_openings.py); static domain - structured rays to a circle R_out.
Physical groups: soil, liner, interior, layer, exterior, pml; wall(_1), liner_inner(_1), liner_outer(_1), outer,
surface. The wall geometry is an independent implementation of src/mesh/wall_paths.jl (cross-checked on import).
"""
import json, math, os, sys, pathlib, resource, time
import numpy as np
def stage(msg):
    if os.environ.get('SHAPES_GMSH_TRACE'):
        print(f'{time.time():.1f} {msg} maxrss={resource.getrusage(resource.RUSAGE_SELF).ru_maxrss/1e6:.2f} GB', flush=True)
import gmsh

GX, GW = np.polynomial.legendre.leggauss(16)
PANELS = 256

# ------------------------------------------------------------------ exact wall geometry
class Piece:
    def __init__(self, kind, **k):
        self.kind = kind; self.__dict__.update(k)
        if kind == 'line':
            self.len = math.hypot(self.q[0] - self.p[0], self.q[1] - self.p[1])
            self.t = ((self.q[0] - self.p[0]) / self.len, (self.q[1] - self.p[1]) / self.len)
        elif kind == 'arc':
            self.len = self.r * self.dt
        else:
            ph = self.t0 + self.dt * np.arange(PANELS + 1) / PANELS
            cum = [0.0]
            for lo, hi in zip(ph[:-1], ph[1:]):
                cum.append(cum[-1] + self._arc(lo, hi))
            self.knots = np.array(cum); self.len = cum[-1]

    def _speed(self, f):
        return math.sqrt((self.a * math.sin(f))**2 + (self.b * math.cos(f))**2)

    def _arc(self, lo, hi):
        return sum(w * (hi - lo) / 2 * self._speed((lo + hi) / 2 + (hi - lo) * z / 2) for z, w in zip(GX, GW))

    def param(self, sig):
        if sig <= 0: return self.t0
        if sig >= self.len: return self.t0 + self.dt
        k = min(max(int(np.searchsorted(self.knots, sig, side='right')) - 1, 0), PANELS - 1)
        lo = self.t0 + self.dt * k / PANELS; hi = self.t0 + self.dt * (k + 1) / PANELS
        f = lo + (hi - lo) * (sig - self.knots[k]) / (self.knots[k + 1] - self.knots[k])
        for _ in range(50):
            step = (self.knots[k] + self._arc(lo, f) - sig) / self._speed(f); f -= step
            if abs(step) < 1e-15: break
        return f

    def eval(self, sig):
        if self.kind == 'line':
            return (self.p[0] + sig * self.t[0], self.p[1] + sig * self.t[1]), self.t, 0.0
        if self.kind == 'arc':
            th = self.t0 + sig / self.r
            return (self.c[0] + self.r * math.cos(th), self.c[1] + self.r * math.sin(th)), (-math.sin(th), math.cos(th)), 1 / self.r
        f = self.param(sig); v = self._speed(f)
        return (self.c[0] + self.a * math.cos(f), self.c[1] + self.b * math.sin(f)), (-self.a * math.sin(f) / v, self.b * math.cos(f) / v), self.a * self.b / v**3


class Path:
    def __init__(self, pieces, symmetry, axis=None):
        self.pieces = pieces; self.start = np.cumsum([0.0] + [p.len for p in pieces])[:-1]; self.L = sum(p.len for p in pieces)
        self.symmetry = symmetry; self.axis = axis
        self.joins = []
        for i, p in enumerate(pieces):
            q = pieces[(i + 1) % len(pieces)]
            xa, ta, ka = p.eval(p.len); xb, tb, kb = q.eval(0.0)
            assert math.hypot(xa[0] - xb[0], xa[1] - xb[1]) < 1e-10 * self.L, 'wall path not closed'
            assert abs(ta[0] * tb[1] - ta[1] * tb[0]) < 1e-9, 'wall path not tangent-continuous'
            if abs(ka - kb) > 1e-12 * max(abs(ka), abs(kb), 2 * math.pi / self.L):
                self.joins.append((self.start[i] + p.len) % self.L)
        self.breaks = sorted(set([(s0) % self.L for s0 in self.start]))

    def locate(self, s):
        s %= self.L
        i = min(max(int(np.searchsorted(self.start, s, side='right')) - 1, 0), len(self.pieces) - 1)
        return i, s - self.start[i]

    def eval(self, s, d=0.0):
        i, sig = self.locate(s); x, t, k = self.pieces[i].eval(sig); n = (t[1], -t[0])
        return (x[0] + d * n[0], x[1] + d * n[1]), n, k

    def kappa(self, s):
        return self.eval(s)[2]

    def bbox(self):
        xs = [self.eval(s)[0] for s in np.linspace(0, self.L, 4001)]
        return min(x for x, _ in xs), min(y for _, y in xs), max(x for x, _ in xs), max(y for _, y in xs)


def circle(c, R):
    return Path([Piece('arc', c=c, r=R, t0=k * math.pi / 2, dt=math.pi / 2) for k in range(4)], 'quarter')

def ellipse(c, a, b):
    return Path([Piece('ellipse', c=c, a=a, b=b, t0=k * math.pi / 2, dt=math.pi / 2) for k in range(4)], 'quarter')

def rounded_rectangle(c, a, b, rf):
    cx, cy = c; P = []
    P.append(Piece('line', p=(cx + a, cy), q=(cx + a, cy + b - rf)))
    P.append(Piece('arc', c=(cx + a - rf, cy + b - rf), r=rf, t0=0.0, dt=math.pi / 2))
    P.append(Piece('line', p=(cx + a - rf, cy + b), q=(cx - a + rf, cy + b)))
    P.append(Piece('arc', c=(cx - a + rf, cy + b - rf), r=rf, t0=math.pi / 2, dt=math.pi / 2))
    P.append(Piece('line', p=(cx - a, cy + b - rf), q=(cx - a, cy - b + rf)))
    P.append(Piece('arc', c=(cx - a + rf, cy - b + rf), r=rf, t0=math.pi, dt=math.pi / 2))
    P.append(Piece('line', p=(cx - a + rf, cy - b), q=(cx + a - rf, cy - b)))
    P.append(Piece('arc', c=(cx + a - rf, cy - b + rf), r=rf, t0=1.5 * math.pi, dt=math.pi / 2))
    P.append(Piece('line', p=(cx + a, cy - b + rf), q=(cx + a, cy)))
    return Path(P, 'quarter')

def horseshoe(c, r, depth, Ri, rc, Rw=None):
    """Crown semicircle r about c; side walls straight (Rw None) or arcs Rw tangent at the springline; fillets rc;
    invert arc Ri with its lowest point depth below c."""
    cx, cy = c; ci = (0.0, -depth + Ri)
    if Rw is None:
        cf = (r - rc, ci[1] - math.sqrt((Ri - rc)**2 - (r - rc)**2)); wall_end = (r, cf[1])
    else:
        cw = (r - Rw, 0.0); d = math.hypot(cw[0] - ci[0], cw[1] - ci[1]); r1 = Rw - rc; r2 = Ri - rc
        a = (r1**2 - r2**2 + d**2) / (2 * d); hh = math.sqrt(r1**2 - a**2)
        ex = ((ci[0] - cw[0]) / d, (ci[1] - cw[1]) / d); px = (cw[0] + a * ex[0], cw[1] + a * ex[1])
        cands = [(px[0] + hh * ex[1], px[1] - hh * ex[0]), (px[0] - hh * ex[1], px[1] + hh * ex[0])]
        cf = max(cands, key=lambda q: q[0]); u = ((cf[0] - cw[0]) / r1, (cf[1] - cw[1]) / r1)
        wall_end = (cw[0] + Rw * u[0], cw[1] + Rw * u[1])
    assert cf[1] < 0, 'horseshoe without side wall'
    beta = math.atan2(cf[1] - ci[1], cf[0] - ci[0]); gw = math.atan2(wall_end[1] - cf[1], wall_end[0] - cf[0])
    T = lambda x, y: (cx + x, cy + y); P = [Piece('arc', c=T(0, 0), r=r, t0=0.0, dt=math.pi)]
    if Rw is None:
        P.append(Piece('line', p=T(-r, 0), q=T(-r, cf[1])))
    else:
        a0 = math.atan2(wall_end[1], wall_end[0] - (r - Rw))
        P.append(Piece('arc', c=T(Rw - r, 0), r=Rw, t0=math.pi, dt=-a0))
    gl = math.pi - gw; bl = math.pi - beta
    P.append(Piece('arc', c=T(-cf[0], cf[1]), r=rc, t0=gl, dt=(bl - gl) % (2 * math.pi)))
    P.append(Piece('arc', c=T(*ci), r=Ri, t0=bl, dt=(beta - bl) % (2 * math.pi)))
    P.append(Piece('arc', c=T(*cf), r=rc, t0=beta % (2 * math.pi), dt=(gw - beta) % (2 * math.pi)))
    if Rw is None:
        P.append(Piece('line', p=T(r, cf[1]), q=T(r, 0)))
    else:
        a0 = math.atan2(wall_end[1], wall_end[0] - (r - Rw))
        P.append(Piece('arc', c=T(r - Rw, 0), r=Rw, t0=a0 % (2 * math.pi), dt=-a0))
    p = Path(P, 'half')
    p.axis = math.pi * r / 2            # crown top: mirror s -> 2 axis - s
    return p

def make_path(sh):
    t = sh['type']; c = tuple(sh['center'])
    if t == 'circle': return circle(c, sh['R'])
    if t == 'ellipse': return ellipse(c, sh['a'], sh['b'])
    if t == 'rounded_rectangle': return rounded_rectangle(c, sh['a'], sh['b'], sh['rf'])
    if t == 'horseshoe': return horseshoe(c, sh['r'], sh['depth'], sh['Ri'], sh['rc'], sh.get('Rw'))
    raise ValueError(t)

# ------------------------------------------------------------------ wall stations
def stations(path, w, rho):
    """Graded arc-length stations with nodes at all joins and exact mirror symmetry."""
    joins = path.joins; L = path.L
    def dist_jump(s):
        return min([min((s - j) % L, (j - s) % L) for j in joins] or [math.inf])
    def h(s):
        k = path.kappa(s); v = w['h_max']
        if k > 0 and w.get('theta_e'): v = min(v, w['theta_e'] / k)
        if joins: v = min(v, w['h_jump'] + (w['growth'] - 1) * dist_jump(s))
        return v / rho
    if path.symmetry == 'quarter':
        lo, hi = 0.0, L / 4
    else:
        lo, hi = path.axis - L / 2, path.axis          # unwrapped: invert bottom -> crown top (right half)
    cuts = sorted(set([lo, hi] + [j + m * L for j in path.breaks for m in (-1, 0, 1) if lo + 1e-12 < j + m * L < hi - 1e-12]))
    def segment(a, b, extra=0):
        xs = np.linspace(a, b, 4001); dens = np.array([1 / h(x) for x in xs])
        F = np.concatenate([[0], np.cumsum((dens[1:] + dens[:-1]) / 2 * np.diff(xs))])
        n = max(1, int(round(F[-1]))) + extra
        return [float(np.interp(F[-1] * j / n, F, xs)) for j in range(n + 1)]
    segs = [segment(a, b) for a, b in zip(cuts[:-1], cuts[1:])]
    if path.symmetry == 'half' and sum(len(s) - 1 for s in segs) % 2:
        # keep the total count divisible by four: one more element on the crown segment ending at the axis
        segs[-1] = segment(cuts[-2], cuts[-1], extra=1)
    half = sorted(set(round(x, 14) for s in segs for x in s))
    half = [x for x in half]
    if path.symmetry == 'quarter':
        allst = half + [L / 2 - x for x in half] + [L / 2 + x for x in half] + [L - x for x in half]
    else:
        allst = half + [2 * path.axis - x for x in half]
    allst = sorted(set(round(x % L, 12) for x in allst))
    out = []
    for x in allst:
        if not out or x - out[-1] > 1e-10 * L: out.append(x)
    if L - out[-1] + out[0] < 1e-10 * L: out.pop()
    assert len(out) % 4 == 0, f'station count {len(out)} not divisible by 4'
    for j in path.joins:
        assert min(abs(((x - j + L / 2) % L) - L / 2) for x in out) < 1e-9 * L, 'join not a station'
    return out

def geometric(first, total, n):
    """Ratio q of n geometric cells with the given first cell and total length."""
    if abs(first * n - total) < 1e-14 * total: return 1.0
    f = lambda q: first * (q**n - 1) / (q - 1) - total
    lo, hi = (1 + 1e-12, 10.0) if first * n < total else (1e-3, 1 - 1e-12)
    for _ in range(200):
        mid = (lo + hi) / 2
        (lo, hi) = (mid, hi) if (f(mid) < 0) == (first * n < total) else (lo, mid)
    return (lo + hi) / 2

# ------------------------------------------------------------------ main
def main(spec_path, out):
    spec = json.loads(pathlib.Path(spec_path).read_text()); out = pathlib.Path(out)
    path = make_path(spec['shape']); rho = float(spec.get('level_factor', 1.0))
    tl = float(spec.get('tl', 0.0)); slip = bool(spec.get('slip', False))
    S = stations(path, spec['wall'], rho); Nw = len(S)
    Nl = int(round(spec.get('liner_layers', 4) * rho)) if tl > 0 else 0
    band = spec['band']; Tb = band['thickness']; first = band['first'] / rho
    nb0 = band['layers']; nb = max(1, int(round(nb0 * rho))); qb = geometric(first, Tb, nb)
    dom = spec['domain']
    # band layer offsets d_k (for the record)
    dk = [first * (qb**k - 1) / (qb - 1) if qb != 1 else first * k for k in range(nb + 1)]
    gmsh.initialize(); gmsh.option.setNumber('General.Terminal', 0); gmsh.model.add('general_opening'); geo = gmsh.model.geo
    pts = {}; lines = {}; groups = {}; surfaces = []
    def point(x, y, comp='shared'):
        k = (round(x, 11), round(y, 11), comp)
        if k not in pts: pts[k] = geo.addPoint(x, y, 0)
        return pts[k]
    def group(dim, name, tags): groups.setdefault((dim, name), []).extend(abs(t) for t in tags)
    def tline(a, b, n=1, ratio=1.0):
        key = tuple(sorted((a, b)))
        if key in lines:
            tag, na, nb_, oldn, oldr = lines[key]; assert oldn == n
            return tag if (a, b) == (na, nb_) else -tag
        tag = geo.addLine(a, b); lines[key] = (tag, a, b, n, ratio)
        geo.mesh.setTransfiniteCurve(tag, n + 1, 'Progression', ratio); return tag
    def tsurf(edges, corners, material, region):
        tag = geo.addPlaneSurface([geo.addCurveLoop(edges)])
        geo.mesh.setTransfiniteSurface(tag, 'Left', corners); geo.mesh.setRecombine(2, tag)
        surfaces.append((tag, material, region)); return tag
    def curve(j, d, comp):
        """Tangential curve of column j on the offset d: exact primitive for lines/arcs, spline for ellipses."""
        a, b = S[j], (S[(j + 1) % Nw] if j + 1 < Nw else S[0] + path.L)
        i, _ = path.locate((a + b) / 2); pc = path.pieces[i]
        xa, _, _ = path.eval(a, d); xb, _, _ = path.eval(b, d)
        pa = point(*xa, comp); pb = point(*xb, comp)
        if pc.kind == 'line':
            tag = geo.addLine(pa, pb)
        elif pc.kind == 'arc':
            tag = geo.addCircleArc(pa, point(*pc.c, 'centre'), pb)
        elif d == 0.0:
            major = point(pc.c[0] + max(pc.a, pc.b) * (pc.a >= pc.b), pc.c[1] + max(pc.a, pc.b) * (pc.a < pc.b), 'centre')
            tag = geo.addEllipseArc(pa, point(*pc.c, 'centre'), major, pb)
        else:
            inner = [point(*path.eval(a + (b - a) * u, d)[0], 'spline%d' % j) for u in (1 / 6, 2 / 6, 3 / 6, 4 / 6, 5 / 6)]
            tag = geo.addSpline([pa] + inner + [pb])
        geo.mesh.setTransfiniteCurve(tag, 2)
        return tag, pa, pb
    columns = []
    wall_c = []; lin_out = []; lin_in = []; band_out = []
    try:
        for j in range(Nw):
            W, p0, p1 = curve(j, 0.0, 'shared'); wall_c.append(W)
            Bc, b0, b1 = curve(j, Tb, 'shared'); band_out.append((Bc, b0, b1))
            nb_j = tline(p0, b0, nb, qb); nb_k = tline(p1, b1, nb, qb)
            tag = tsurf([nb_j, Bc, -nb_k, -W], [p0, b0, b1, p1], 'soil', 'interior')
            columns.append(('band', tag, j))
            if tl > 0:
                if slip:
                    O, o0, o1 = curve(j, 0.0, 'liner')
                else:
                    O, o0, o1 = W, p0, p1
                lin_out.append(O)
                I, i0, i1 = curve(j, -tl, 'shared'); lin_in.append(I)
                lj = tline(i0, o0, Nl); lk = tline(i1, o1, Nl)
                tag = tsurf([lj, O, -lk, -I], [i0, o0, o1, i1], 'liner', 'interior')
                columns.append(('liner', tag, j))
        group(1, 'wall', wall_c); group(1, 'wall_1', wall_c)
        if tl > 0:
            for nm, cs in (('liner_outer', lin_out), ('liner_inner', lin_in)):
                group(1, nm, cs); group(1, nm + '_1', cs)
        bx0, by0, bx1, by1 = path.bbox()
        record = dict(stations=S, Nw=Nw, Nl=Nl, band_layers=nb, band_ratio=qb, band_first=first, band_thickness=Tb,
                      band_offsets=dk, perimeter=path.L, joins=path.joins, level_factor=rho, bbox=[bx0, by0, bx1, by1])
        if dom['type'] == 'static':
            cxy = dom.get('center') or [(bx0 + bx1) / 2, (by0 + by1) / 2]; Rout = dom['R_out']
            cpt = point(*cxy, 'centre'); outer = []; rays = []
            nt = dom['cells']; qt = dom['ratio']
            Q = []
            for j in range(Nw):
                (bx, by) = path.eval(S[j], Tb)[0]; th = math.atan2(by - cxy[1], bx - cxy[0])
                Q.append(point(cxy[0] + Rout * math.cos(th), cxy[1] + Rout * math.sin(th)))
            for j in range(Nw):
                rays.append(tline(band_out[j][1], Q[j], nt, qt))
            for j in range(Nw):
                k = (j + 1) % Nw; arc = geo.addCircleArc(Q[j], cpt, Q[k]); geo.mesh.setTransfiniteCurve(arc, 2); outer.append(arc)
                tsurf([rays[j], arc, -rays[k], -band_out[j][0]], [band_out[j][1], Q[j], Q[k], band_out[k][1]], 'soil', 'interior')
            group(1, 'outer', outer)
            record.update(domain='static', R_out=Rout, transition_cells=nt, transition_ratio=qt)
        else:
            p = dom; half = p['halfspace']; a, d, top, Lx, Ly, Lp = (p[k] for k in ('a', 'd', 'top', 'Lx', 'Ly', 'Lpml'))
            cxy = p.get('patch_center') or [(bx0 + bx1) / 2, (by0 + by1) / 2]; Ls = p['Ls']
            ns = int(math.ceil(2 * Ls * (1.0 if p.get('patch_fixed') else rho) / p['patch_h'])); ns += ns % 2
            def axis(lo, hi, special, patch, hm):
                marks = {lo, hi, *special}; aa, bb, n = patch; marks.update(aa + (bb - aa) * j / n for j in range(n + 1))
                marks = sorted(marks); ans = [marks[0]]
                for u, v in zip(marks, marks[1:]):
                    n_ = 1 if (aa - 1e-10 <= u and v <= bb + 1e-10) else max(1, math.ceil((v - u) / hm))
                    ans.extend(u + (v - u) * j / n_ for j in range(1, n_ + 1))
                return ans
            npml = p['Npml']
            xsp = [-Lx, -a, a, Lx] + [-Lx - Lp + Lp * j / npml for j in range(npml + 1)] + [Lx + Lp * j / npml for j in range(npml + 1)]
            ysp = ([-Ly, -d, 0.0] if half else [-Ly, -d, top, Ly]) + [-Ly - Lp + Lp * j / npml for j in range(npml + 1)]
            if not half: ysp += [Ly + Lp * j / npml for j in range(npml + 1)]
            xs = axis(-Lx - Lp, Lx + Lp, xsp, (cxy[0] - Ls, cxy[0] + Ls, ns), p['hmax'])
            ys = axis(-Ly - Lp, 0.0 if half else Ly + Lp, ysp, (cxy[1] - Ls, cxy[1] + Ls, ns), p['hmax'])
            assert -a < cxy[0] - Ls and cxy[0] + Ls < a and -d < cxy[1] - Ls and cxy[1] + Ls < (0 if half else top), 'patch outside DRM interior'
            for x0, x1 in zip(xs, xs[1:]):
                for y0, y1 in zip(ys, ys[1:]):
                    x, y = (x0 + x1) / 2, (y0 + y1) / 2
                    if abs(x - cxy[0]) < Ls - 1e-10 and abs(y - cxy[1]) < Ls - 1e-10: continue
                    vs = [point(x0, y0), point(x1, y0), point(x1, y1), point(x0, y1)]
                    es = [tline(vs[j], vs[(j + 1) % 4]) for j in range(4)]
                    reg = 'pml' if abs(x) > Lx or y < -Ly or (not half and y > Ly) else 'interior' if abs(x) < a and y > -d and (half or y < top) else 'exterior'
                    tsurf(es, vs, 'soil', reg)
                    for e, (q0, q1) in zip(es, (((x0, y0), (x1, y0)), ((x1, y0), (x1, y1)), ((x1, y1), (x0, y1)), ((x0, y1), (x0, y0)))):
                        if all(abs(q[0]) >= Lx + Lp - 1e-10 for q in (q0, q1)) or all(q[1] <= -Ly - Lp + 1e-10 for q in (q0, q1)) or (not half and all(q[1] >= Ly + Lp - 1e-10 for q in (q0, q1))):
                            group(1, 'outer', [e])
                        if half and all(abs(q[1]) < 1e-10 for q in (q0, q1)): group(1, 'surface', [e])
            # patch square: segments on the axis marks (shared with the structured box)
            xin = [x for x in xs if cxy[0] - Ls - 1e-10 <= x <= cxy[0] + Ls + 1e-10]
            yin = [y for y in ys if cxy[1] - Ls - 1e-10 <= y <= cxy[1] + Ls + 1e-10]
            ring = [(xin[-1], y) for y in yin] + [(x, yin[-1]) for x in reversed(xin[:-1])] + [(xin[0], y) for y in reversed(yin[:-1])] + [(x, yin[0]) for x in xin[1:-1]]
            sq = [point(*q) for q in ring]
            sq_lines = [tline(sq[j], sq[(j + 1) % len(sq)]) for j in range(len(sq))]
            inner_loop = geo.addCurveLoop([band_out[j][0] for j in range(Nw)])
            outer_loop = geo.addCurveLoop(sq_lines)
            ts = geo.addPlaneSurface([outer_loop, inner_loop]); geo.mesh.setRecombine(2, ts)
            surfaces.append((ts, 'soil', 'interior')); transition = ts
            record.update(domain='box', patch_center=cxy, Ls=Ls, patch_cells=ns, xlines=xs, ylines=ys, transition='unstructured recombined quads (Frontal-Delaunay for quads, Blossom)')
        interior_pts = set()
        geo.synchronize()
        # region DRM layer: exterior box cells touching an interior cell
        if dom['type'] != 'static':
            inter = set()
            for tag, mat, reg in surfaces:
                if reg == 'interior':
                    for dim, t in gmsh.model.getBoundary([(2, tag)], combined=False, oriented=False, recursive=True):
                        inter.add(t)
            for n_, (tag, mat, reg) in enumerate(surfaces):
                if reg == 'exterior':
                    bs = {t for dim, t in gmsh.model.getBoundary([(2, tag)], combined=False, oriented=False, recursive=True)}
                    if bs & inter: surfaces[n_] = (tag, mat, 'layer')
        for tag, mat, reg in surfaces:
            group(2, mat, [tag]); group(2, reg, [tag])
        for (dim, name), tags in groups.items():
            k = gmsh.model.addPhysicalGroup(dim, sorted(set(tags))); gmsh.model.setPhysicalName(dim, k, name)
        stage('geometry built')
        gmsh.option.setNumber('Mesh.RecombinationAlgorithm', 1)
        gmsh.option.setNumber('Mesh.MeshSizeExtendFromBoundary', 1)
        gmsh.option.setNumber('Mesh.MeshSizeFromPoints', 0)
        gmsh.option.setNumber('Mesh.MeshSizeFromCurvature', 0)
        gmsh.option.setNumber('Mesh.SecondOrderIncomplete', 0)
        gmsh.option.setNumber('Mesh.MshFileVersion', 4.1); gmsh.option.setNumber('Mesh.Binary', 0)
        # Unstructured transition: Frontal-Delaunay (6) or Delaunay (5) with Blossom recombination; the first
        # variant that yields only quadrilaterals is kept (recorded).
        for alg in ((6, 5, 8) if dom['type'] != 'static' else (6,)):
            if dom['type'] != 'static': gmsh.model.mesh.setAlgorithm(2, transition, alg)
            gmsh.model.mesh.generate(2)
            types = list(gmsh.model.mesh.getElementTypes(2))
            stage(f'generated alg {alg} types {types}')
            if types == [3]: break
            gmsh.model.mesh.clear()
        assert types == [3], f'non-quadrilateral elements generated: {types}'
        record['transition_algorithm'] = alg if dom['type'] != 'static' else None
        if dom['type'] != 'static':
            # quad-dominant quality: quasi-structured re-optimization and Laplace smoothing of the transition only
            def qual():
                _, tg, _ = gmsh.model.mesh.getElements(2, transition)
                qs = gmsh.model.mesh.getElementQualities(list(tg[0]), 'minSJ'); return min(qs), int(sum(1 for v in qs if v < 0.5))
            record['transition_quality_raw'] = qual()
            for meth, kw in ((('QuadQuasiStructured', {}),) if os.environ.get('SHAPES_GMSH_QQS') else ()) + (('Laplace2D', {'niter': 5}),):
                gmsh.model.mesh.optimize(meth, dimTags=[(2, transition)], **kw); stage('optimized ' + meth)
            assert list(gmsh.model.mesh.getElementTypes(2)) == [3], 'optimization introduced non-quadrilaterals'
            record['transition_quality'] = qual()
        gmsh.model.mesh.setOrder(2); stage('order 2')
        assert list(gmsh.model.mesh.getElementTypes(2)) == [10], 'complete Q9 required'
        # exact normal-offset node placement in the lining and band columns
        moved = {}; maxshift = 0.0
        for kind, tag, j in columns:
            a, b = S[j], (S[j + 1] if j + 1 < Nw else S[0] + path.L); sm = (a + b) / 2
            etypes, etags, enodes = gmsh.model.mesh.getElements(2, tag)
            nodes = np.array(enodes[0], dtype=np.int64).reshape(-1, 9)
            for el in nodes:
                sd = []
                for t in el[:4]:
                    x, _, _, _ = gmsh.model.mesh.getNode(int(t))
                    best = None
                    for s_ in (a, b):
                        (cx_, cy_), n, _ = path.eval(s_)
                        dd = (x[0] - cx_) * n[0] + (x[1] - cy_) * n[1]
                        res = math.hypot(x[0] - cx_ - dd * n[0], x[1] - cy_ - dd * n[1])
                        if best is None or res < best[0]: best = (res, s_, dd)
                    assert best[0] < 1e-8 * path.L, 'column corner off its normal line'
                    sd.append((best[1], best[2]))
                target = list(sd)
                for (i0, i1) in ((0, 1), (1, 2), (2, 3), (3, 0)):
                    (sa, da), (sb, db) = sd[i0], sd[i1]
                    target.append((sa, (da + db) / 2) if abs(sa - sb) < 1e-12 * path.L else (sm, (da + db) / 2))
                target.append((sm, sum(q[1] for q in sd) / 4))
                for t, (s_, d_) in zip(el, target):
                    X, _, _ = path.eval(s_, d_)
                    t = int(t)
                    if t in moved:
                        assert math.hypot(moved[t][0] - X[0], moved[t][1] - X[1]) < 1e-9 * path.L, 'inconsistent exact node placement'
                        continue
                    x, pc, dim, tg = gmsh.model.mesh.getNode(t)
                    maxshift = max(maxshift, math.hypot(x[0] - X[0], x[1] - X[1]))
                    gmsh.model.mesh.setNode(t, [X[0], X[1], 0.0], pc); moved[t] = X
        stage('exact placement'); record['exact_nodes_moved'] = len(moved); record['max_exact_shift'] = maxshift
        etypes, etags, _ = gmsh.model.mesh.getElements(2)
        record['elements'] = int(sum(len(t) for t in etags))
        record['gmsh'] = gmsh.option.getString('General.Version'); record['spec'] = spec
        gmsh.write(str(out))
        out.with_suffix('.design.json').write_text(json.dumps(record, indent=1))
    finally:
        gmsh.finalize()

if __name__ == '__main__':
    main(sys.argv[1], sys.argv[2])
