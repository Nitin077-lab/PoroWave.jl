#!/usr/bin/env python3
"""Independent plane-strain static FE for a lined opening of general shape (no PoroWave code, mesh or routine).

  usage: python3 indep_static_fe.py case.json out.json

* geometry: own implementation of the horseshoe / rounded rectangle / circle walls (lines and circular arcs);
  lining of uniform thickness t along the wall normal (offset arcs and lines), bonded to the ground;
* mesh: unstructured 6-node triangles from Gmsh (curved boundary edges on the exact arcs), graded by distance to
  the wall and to the curvature jumps; outer circle R_out;
* elements: P2 displacement; ground drained (nu < 0.5, displacement only) or ideal undrained (nu = 0.5,
  Crouzeix-Raviart P2+bubble displacement with discontinuous P1 pressure, INDEP_P=1, the default; INDEP_P=0 gives
  discontinuous P0 pressure); lining P2 displacement only;
* loading: outer-circle displacement of the uniform far field (no opening), traction-free intrados;
* outputs: lining thrust N, moment M (about the mid-surface, + = tension on the ground-side fibre) and shear V
  on sections along the local wall normal at prescribed wall arc-length stations, ground-side wall hoop stress
  and chord convergence Delta d of the intrados.
Arc length s: horseshoe from the right springline, rounded rectangle from the middle of the right side,
counter-clockwise (the convention of the PoroWave problem files).
"""
import json, math, sys, time
import numpy as np
import scipy.sparse as sp
import scipy.sparse.linalg as spla
from scipy.spatial import cKDTree
import gmsh

# ------------------------------------------------------------------ geometry (lines and arcs only)
class Seg:
    def __init__(self, kind, **k):
        self.kind = kind; self.__dict__.update(k)
        if kind == 'line':
            self.len = math.dist(self.p, self.q); self.t = ((self.q[0] - self.p[0]) / self.len, (self.q[1] - self.p[1]) / self.len)
        else:
            self.len = self.r * self.dt
    def at(self, u, d=0.0):
        """point at local arc length u, offset d along the outward normal; tangent; curvature of the wall."""
        if self.kind == 'line':
            n = (self.t[1], -self.t[0]); return (self.p[0] + u * self.t[0] + d * n[0], self.p[1] + u * self.t[1] + d * n[1]), self.t, n
        th = self.t0 + u / self.r; n = (math.cos(th), math.sin(th))
        return (self.c[0] + (self.r + d) * n[0], self.c[1] + (self.r + d) * n[1]), (-n[1], n[0]), n

class Wall:
    def __init__(self, segs):
        self.segs = segs; self.cum = np.cumsum([0] + [s.len for s in segs]); self.L = self.cum[-1]
        self.joins = [self.cum[i + 1] % self.L for i in range(len(segs))
                      if (segs[i].kind != segs[(i + 1) % len(segs)].kind) or (segs[i].kind == 'arc' and abs(segs[i].r - segs[(i + 1) % len(segs)].r) > 1e-12)]
    def at(self, s, d=0.0):
        s %= self.L; i = min(int(np.searchsorted(self.cum, s, side='right')) - 1, len(self.segs) - 1)
        return self.segs[i].at(s - self.cum[i], d)
    def project(self, p):
        """Nearest wall point of p: (s, d, t, n) with d the signed distance along the outward (ground-side) normal."""
        best = None
        for i, sg in enumerate(self.segs):
            if sg.kind == 'line':
                u = (p[0] - sg.p[0]) * sg.t[0] + (p[1] - sg.p[1]) * sg.t[1]; u = min(max(u, 0.0), sg.len)
            else:
                rel = (math.atan2(p[1] - sg.c[1], p[0] - sg.c[0]) - sg.t0) % (2 * math.pi)
                if rel > sg.dt: rel = sg.dt if rel - sg.dt < 2 * math.pi - rel else 0.0
                u = rel * sg.r
            q, t, n = sg.at(u); dist = math.hypot(p[0] - q[0], p[1] - q[1])
            if best is None or dist < best[0] - 1e-14:
                best = (dist, (self.cum[i] + u) % self.L, (p[0] - q[0]) * n[0] + (p[1] - q[1]) * n[1], t, n)
        return best[1:]

def horseshoe(c, r, depth, Ri, rc):
    cx, cy = c; yi = -depth + Ri; yf = yi - math.sqrt((Ri - rc)**2 - (r - rc)**2)
    beta = math.atan2(yf - yi, (r - rc)); T = lambda x, y: (cx + x, cy + y)
    return Wall([Seg('arc', c=T(0, 0), r=r, t0=0.0, dt=math.pi),
                 Seg('line', p=T(-r, 0), q=T(-r, yf)),
                 Seg('arc', c=T(-(r - rc), yf), r=rc, t0=math.pi, dt=-beta),
                 Seg('arc', c=T(0, yi), r=Ri, t0=math.pi - beta, dt=math.pi + 2 * beta),
                 Seg('arc', c=T(r - rc, yf), r=rc, t0=2 * math.pi + beta, dt=-beta),
                 Seg('line', p=T(r, yf), q=T(r, 0))])

def rounded_rectangle(c, a, b, rf):
    cx, cy = c; T = lambda x, y: (cx + x, cy + y); h = math.pi / 2
    return Wall([Seg('line', p=T(a, 0), q=T(a, b - rf)), Seg('arc', c=T(a - rf, b - rf), r=rf, t0=0, dt=h),
                 Seg('line', p=T(a - rf, b), q=T(-a + rf, b)), Seg('arc', c=T(-a + rf, b - rf), r=rf, t0=h, dt=h),
                 Seg('line', p=T(-a, b - rf), q=T(-a, -b + rf)), Seg('arc', c=T(-a + rf, -b + rf), r=rf, t0=2 * h, dt=h),
                 Seg('line', p=T(-a + rf, -b), q=T(a - rf, -b)), Seg('arc', c=T(a - rf, -b + rf), r=rf, t0=3 * h, dt=h),
                 Seg('line', p=T(a, -b + rf), q=T(a, 0))])

def circle(c, R):
    return Wall([Seg('arc', c=c, r=R, t0=k * math.pi / 2, dt=math.pi / 2) for k in range(4)])

# ------------------------------------------------------------------ mesh
def build_mesh(wall, t, Rout, center, h_wall, h_join, h_far, Tb=0.1):
    """Structured P2 triangles (transfinite, alternating diagonals) in the lining and a ground band of thickness Tb
    along the wall normal, one patch per wall segment (graded towards curvature jumps); unstructured triangles in
    the rest of the ground up to the outer circle R_out."""
    gmsh.initialize(); gmsh.option.setNumber('General.Terminal', 0); gmsh.model.add('indep'); g = gmsh.model.geo
    pts = {}
    def P(x):
        k = (round(x[0], 11), round(x[1], 11))
        if k not in pts: pts[k] = g.addPoint(x[0], x[1], 0)
        return pts[k]
    # every wall segment is split at its midpoint; a half touching a curvature jump is graded geometrically from
    # h_join at the jump (ratio <= 1.12) to h_wall
    jumps0 = [i for i in range(len(wall.segs)) if (wall.segs[i].kind != wall.segs[i - 1].kind) or (wall.segs[i].kind == 'arc' and abs(wall.segs[i].r - wall.segs[i - 1].r) > 1e-12)]
    segs = []; jend = []                         # jend: None, 'start' or 'end' (position of the jump)
    for i, sg in enumerate(wall.segs):
        js = i in jumps0; je = ((i + 1) % len(wall.segs)) in jumps0
        if sg.kind == 'line':
            m = ((sg.p[0] + sg.q[0]) / 2, (sg.p[1] + sg.q[1]) / 2); halves = [Seg('line', p=sg.p, q=m), Seg('line', p=m, q=sg.q)]
        else:
            halves = [Seg('arc', c=sg.c, r=sg.r, t0=sg.t0, dt=sg.dt / 2), Seg('arc', c=sg.c, r=sg.r, t0=sg.t0 + sg.dt / 2, dt=sg.dt / 2)]
        segs += halves; jend += ['start' if js else None, 'end' if je else None]
    def curve(sgm, d):
        a = P(sgm.at(0.0, d)[0]); b = P(sgm.at(sgm.len, d)[0])
        return g.addLine(a, b) if sgm.kind == 'line' else g.addCircleArc(a, P(sgm.c), b)
    offs = ([-t] if t > 0 else []) + [0.0, Tb]
    C = {d: [curve(sgm, d) for sgm in segs] for d in offs}
    R = {}
    for i, sgm in enumerate(segs):
        for (d0, d1) in zip(offs[:-1], offs[1:]):
            R[(i, d0)] = g.addLine(P(sgm.at(0.0, d0)[0]), P(sgm.at(0.0, d1)[0]))
    nl = max(4, int(math.ceil(t / h_wall))) if t > 0 else 0; nb = max(6, int(math.ceil(1.5 * Tb / h_wall)))
    def geometric(first, total, n):
        lo, hi = 1.0 + 1e-12, 3.0
        for _ in range(200):
            mid = (lo + hi) / 2
            (lo, hi) = (mid, hi) if first * (mid**n - 1) / (mid - 1) < total else (lo, mid)
        return (lo + hi) / 2
    lin_s = []; band_s = []
    for i, sgm in enumerate(segs):
        k = (i + 1) % len(segs)
        if jend[i] is None or sgm.len <= h_join * 3:
            n = max(2, int(math.ceil(sgm.len / h_wall))); ratio = 1.0
        else:
            n = max(3, int(math.ceil(sgm.len / h_wall)) + int(math.ceil(math.log(max(h_wall / h_join, 1.0)) / math.log(1.12))))
            ratio = geometric(h_join, sgm.len, n) if h_join * n < sgm.len else 1.0
            if jend[i] == 'end': ratio = 1.0 / ratio
        for d in offs:
            g.mesh.setTransfiniteCurve(C[d][i], n + 1, 'Progression', ratio)
        for (d0, d1) in zip(offs[:-1], offs[1:]):
            for j in (i, k):
                g.mesh.setTransfiniteCurve(R[(j, d0)], (nl if d0 < 0 else nb) + 1, "Progression", 1.0 if d0 < 0 else 1.1)
            loop = g.addCurveLoop([R[(i, d0)], C[d1][i], -R[(k, d0)], -C[d0][i]])
            sf = g.addPlaneSurface([loop]); (lin_s if d0 < 0 else band_s).append(sf)
    for sf in lin_s + band_s:
        g.mesh.setTransfiniteSurface(sf, 'Alternate')
    cpt = g.addPoint(*center, 0); op = [g.addPoint(center[0] + Rout * math.cos(k * math.pi / 2), center[1] + Rout * math.sin(k * math.pi / 2), 0) for k in range(4)]
    oc = [g.addCircleArc(op[k], cpt, op[(k + 1) % 4]) for k in range(4)]
    far = g.addPlaneSurface([g.addCurveLoop(oc), g.addCurveLoop(C[Tb])])
    g.synchronize()
    groups = [(2, band_s + [far], 'soil'), (1, oc, 'outer'), (1, C[0.0], 'wall')] + ([(2, lin_s, 'liner'), (1, C[-t], 'inner')] if t > 0 else [])
    for dim, tags, name in groups:
        kk = gmsh.model.addPhysicalGroup(dim, tags); gmsh.model.setPhysicalName(dim, kk, name)
    f1 = gmsh.model.mesh.field.add('Distance'); gmsh.model.mesh.field.setNumbers(f1, 'CurvesList', C[Tb]); gmsh.model.mesh.field.setNumber(f1, 'Sampling', 2000)
    f2 = gmsh.model.mesh.field.add('MathEval'); gmsh.model.mesh.field.setString(f2, 'F', f'min({h_far},{2 * h_wall}+0.25*F{f1})')
    gmsh.model.mesh.field.setAsBackgroundMesh(f2)
    for k_, v in (('Mesh.MeshSizeExtendFromBoundary', 0), ('Mesh.MeshSizeFromPoints', 0), ('Mesh.MeshSizeFromCurvature', 0), ('Mesh.Algorithm', 6)):
        gmsh.option.setNumber(k_, v)
    gmsh.model.mesh.generate(2); gmsh.model.mesh.setOrder(2)
    tags, xyz, _ = gmsh.model.mesh.getNodes(); X = xyz.reshape(-1, 3)[:, :2]; idx = {int(tg): i for i, tg in enumerate(tags)}
    def elems(name):
        out = []
        for dim, ptag in gmsh.model.getPhysicalGroups(2):
            if gmsh.model.getPhysicalName(dim, ptag) != name: continue
            for ent in gmsh.model.getEntitiesForPhysicalGroup(dim, ptag):
                et, etg, en = gmsh.model.mesh.getElements(dim, ent)
                for typ, nodes in zip(et, en):
                    assert typ == 9, 'P2 triangles expected'
                    out.append(np.array([idx[int(v)] for v in nodes]).reshape(-1, 6))
        return np.vstack(out)
    def bnodes(name):
        for dim, ptag in gmsh.model.getPhysicalGroups(1):
            if gmsh.model.getPhysicalName(dim, ptag) == name:
                nt, _ = gmsh.model.mesh.getNodesForPhysicalGroup(dim, ptag); return np.array(sorted(idx[int(v)] for v in nt))
    Es = elems('soil'); El = elems('liner') if t > 0 else np.zeros((0, 6), int)
    outer = bnodes('outer'); gmsh.finalize()
    return X, Es, El, outer

# ------------------------------------------------------------------ P2 triangle
# reference nodes (0,0),(1,0),(0,1), mids 01, 12, 20 (Gmsh order)
def p2(xi, eta):
    l1 = 1 - xi - eta; l2 = xi; l3 = eta
    N = np.array([l1 * (2 * l1 - 1), l2 * (2 * l2 - 1), l3 * (2 * l3 - 1), 4 * l1 * l2, 4 * l2 * l3, 4 * l3 * l1])
    dxi = np.array([-(4 * l1 - 1), 4 * l2 - 1, 0, 4 * (l1 - l2), 4 * l3, -4 * l3])
    deta = np.array([-(4 * l1 - 1), 0, 4 * l3 - 1, -4 * l2, 4 * l2, 4 * (l1 - l3)])
    return N, np.vstack([dxi, deta])

# 7-point degree-5 rule
_a = 0.059715871789770; _b = 0.470142064105115; _c = 0.797426985353087; _d = 0.101286507323456
TQ = [(1 / 3, 1 / 3, 0.225)] + [(x, y, 0.132394152788506) for x, y in ((_b, _b), (_a, _b), (_b, _a))] + \
     [(x, y, 0.125939180544827) for x, y in ((_d, _d), (_c, _d), (_d, _c))]
TQ = [(x, y, w / 2) for x, y, w in TQ]
SH = [p2(x, y) for x, y, _ in TQ]

def bmat(dN):
    B = np.zeros((3, 12)); B[0, 0::2] = dN[0]; B[1, 1::2] = dN[1]; B[2, 0::2] = dN[1]; B[2, 1::2] = dN[0]; return B

def Dmat(E, nu):
    lam = E * nu / ((1 + nu) * (1 - 2 * nu)); G = E / (2 * (1 + nu))
    return np.array([[lam + 2 * G, lam, 0], [lam, lam + 2 * G, 0], [0, 0, G]])

def bubble(xi, eta):
    l1 = 1 - xi - eta
    return 27 * l1 * xi * eta, np.array([27 * eta * (l1 - xi), 27 * xi * (l1 - eta)])

import os
PORDER = int(os.environ.get('INDEP_P', '1'))
PSCALE = 1.0
def solve(X, Es, El, outer, soil, liner, ubc):
    """Drained: P2 displacement. Ideal undrained ground: Crouzeix-Raviart P2+bubble / discontinuous P1 pressure
    (inf-sup stable, element-wise conservative); the lining is P2 displacement only."""
    n = X.shape[0]; undrained = soil['nu'] >= 0.5 - 1e-14
    rows, cols, vals = [], [], []
    def add(dofs_r, dofs_c, K):
        rr, cc = np.meshgrid(dofs_r, dofs_c, indexing='ij'); rows.append(rr.ravel()); cols.append(cc.ravel()); vals.append(K.ravel())
    G = soil['G']; ne = len(Es); global PSCALE; PSCALE = liner['E']   # balances the pressure block against the stiffest material
    bub = (2 * n + 2 * np.arange(ne)[:, None] + np.arange(2)[None, :]) if undrained else None
    npr = 3 if PORDER == 1 else 1
    pre = (2 * n + 2 * ne + npr * np.arange(ne)[:, None] + np.arange(npr)[None, :]) if undrained else None
    ndof = 2 * n + ((2 + npr) * ne if undrained else 0)
    Dd = None if undrained else Dmat(2 * G * (1 + soil['nu']), soil['nu'])
    Dl = Dmat(liner['E'], liner['nu'])
    Ddev = np.array([[2 * G, 0, 0], [0, 2 * G, 0], [0, 0, G]])   # 2G eps with engineering shear
    for E_, D, mixed in ((Es, Ddev if undrained else Dd, undrained), (El, Dl, False)):
        for ie, el in enumerate(E_):
            xe = X[el]; dofs = np.ravel(np.column_stack([2 * el, 2 * el + 1]))
            if mixed: dofs = np.concatenate([dofs, bub[ie]])
            m = len(dofs); K = np.zeros((m, m)); Bp = np.zeros((3 if PORDER == 1 else 1, m))
            for (x, y, w), (N, dN) in zip(TQ, SH):
                J = dN @ xe; dj = np.linalg.det(J); assert dj > 0, 'inverted element'
                dX = np.linalg.solve(J, dN); B = bmat(dX)
                if mixed:
                    _, db = bubble(x, y); dbx = np.linalg.solve(J, db)
                    Bb = np.array([[dbx[0], 0], [0, dbx[1]], [dbx[1], dbx[0]]]); B = np.hstack([B, Bb])
                K += w * dj * B.T @ D @ B
                if mixed:
                    div = B[0] + B[1]; q = np.array([1.0, x, y]) if PORDER == 1 else np.array([1.0])
                    Bp += -w * dj * np.outer(q, div)
            add(dofs, dofs, K)
            if mixed:
                add(pre[ie], dofs, PSCALE * Bp); add(dofs, pre[ie], PSCALE * Bp.T)   # pressure unknown p/PSCALE
    A = sp.csr_matrix((np.concatenate(vals), (np.concatenate(rows), np.concatenate(cols))), shape=(ndof, ndof))
    fixed = np.ravel(np.column_stack([2 * outer, 2 * outer + 1])); g = np.zeros(ndof)
    for k in outer: g[2 * k], g[2 * k + 1] = ubc(*X[k])
    used = np.zeros(ndof, bool); allnodes = np.unique(np.concatenate([Es.ravel(), El.ravel()]))
    used[np.ravel(np.column_stack([2 * allnodes, 2 * allnodes + 1]))] = True
    if undrained: used[2 * n:] = True
    free = np.setdiff1d(np.flatnonzero(used), fixed)
    rhs = -(A @ g)[free]; Aff = A[free][:, free].tocsc()
    t0 = time.time(); lu = spla.splu(Aff, permc_spec='COLAMD'); x = lu.solve(rhs)
    for _ in range(3): x += lu.solve(rhs - Aff @ x)          # iterative refinement
    res = np.linalg.norm(Aff @ x - rhs) / max(np.linalg.norm(rhs), 1e-300)
    u = g.copy(); u[free] = x
    return u, (bub, pre), dict(dofs=int(len(free)), solve_s=time.time() - t0, residual=float(res), undrained=undrained,
                               ground_element=('Crouzeix-Raviart P2+bubble/P1disc' if PORDER == 1 else 'P2+bubble/P0disc') if undrained else 'P2')

# ------------------------------------------------------------------ evaluation
class Locator:
    def __init__(self, X, E):
        self.X = X; self.E = E; self.tree = cKDTree(X[E].mean(axis=1))
        self.size = np.max(np.linalg.norm(X[E[:, :3]] - X[E[:, :3]].mean(axis=1, keepdims=True), axis=2), axis=1)
    def find(self, p, k=24, tol=1e-9):
        _, cand = self.tree.query(p, k=min(k, len(self.E))); cand = np.atleast_1d(cand)
        C = self.X[self.E[cand, :3]]
        v0 = C[:, 1] - C[:, 0]; v1 = C[:, 2] - C[:, 0]; w = np.asarray(p) - C[:, 0]
        det = v0[:, 0] * v1[:, 1] - v0[:, 1] * v1[:, 0]
        a = (w[:, 0] * v1[:, 1] - w[:, 1] * v1[:, 0]) / det; b = (v0[:, 0] * w[:, 1] - v0[:, 1] * w[:, 0]) / det
        lmin = np.minimum(np.minimum(1 - a - b, a), b)
        hits = []
        for i in np.argsort(-lmin)[:4]:
            if lmin[i] < -0.05: break
            xe = self.X[self.E[cand[i]]].tolist(); xi, eta = float(a[i]), float(b[i]); px, py = float(p[0]), float(p[1])
            for _ in range(30):
                l1 = 1 - xi - eta
                N = (l1 * (2 * l1 - 1), xi * (2 * xi - 1), eta * (2 * eta - 1), 4 * l1 * xi, 4 * xi * eta, 4 * eta * l1)
                dX = (-(4 * l1 - 1), 4 * xi - 1, 0.0, 4 * (l1 - xi), 4 * eta, -4 * eta)
                dE = (-(4 * l1 - 1), 0.0, 4 * eta - 1, -4 * xi, 4 * xi, 4 * (l1 - eta))
                rx = sum(N[j] * xe[j][0] for j in range(6)) - px; ry = sum(N[j] * xe[j][1] for j in range(6)) - py
                a11 = sum(dX[j] * xe[j][0] for j in range(6)); a12 = sum(dE[j] * xe[j][0] for j in range(6))
                a21 = sum(dX[j] * xe[j][1] for j in range(6)); a22 = sum(dE[j] * xe[j][1] for j in range(6))
                dd = a11 * a22 - a12 * a21; s1 = (a22 * rx - a12 * ry) / dd; s2 = (-a21 * rx + a11 * ry) / dd
                xi -= s1; eta -= s2
                if abs(s1) + abs(s2) < 1e-14: break
            if min(1 - xi - eta, xi, eta) >= -tol: hits.append((int(cand[i]), np.array([xi, eta])))
        return hits

def stress_at(X, el, u, xi, D, extra=None):
    """extra = (bubble dofs, pressure dofs) of an undrained ground element."""
    xe = X[el]; N, dN = p2(*xi); J = dN @ xe; dX = np.linalg.solve(J, dN)
    ue = np.ravel(np.column_stack([u[2 * el], u[2 * el + 1]]))
    B = bmat(dX); U = N @ np.column_stack([u[2 * el], u[2 * el + 1]]); p = 0.0
    if extra is not None:
        bd, pd = extra; bv, db = bubble(*xi); dbx = np.linalg.solve(J, db)
        B = np.hstack([B, np.array([[dbx[0], 0], [0, dbx[1]], [dbx[1], dbx[0]]])]); ue = np.concatenate([ue, u[bd]])
        U = U + bv * u[bd]; p = PSCALE * float((np.array([1.0, xi[0], xi[1]]) if len(pd) == 3 else np.array([1.0])) @ u[pd])
    s = D @ (B @ ue)
    sig = np.array([[s[0], s[2]], [s[2], s[1]]]) - p * np.eye(2)
    return sig, U, p

# ------------------------------------------------------------------ patch recovery (SPR)
def quadrature_data(X, E, u, D, wall, extra=None, keep=None):
    """Stresses at the 7 quadrature points of the elements E (optionally only those with keep(e)), in the local wall
    frame (t, n) of the projection of each point: arrays s, d, s_tt, s_tn."""
    S, Dn, Ftt, Ftn = [], [], [], []
    for e, el in enumerate(E):
        if keep is not None and not keep(e): continue
        xe = X[el]
        for x_, y_, _ in TQ:
            sig, _, _ = stress_at(X, el, u, (x_, y_), D, None if extra is None else extra(e))
            N, _ = p2(x_, y_); q = N @ xe; s_, d_, t, n = wall.project((float(q[0]), float(q[1])))
            t = np.array(t); n = np.array(n)
            S.append(s_); Dn.append(d_); Ftt.append(t @ sig @ t); Ftn.append(t @ sig @ n)
    return np.array(S), np.array(Dn), np.array(Ftt), np.array(Ftn)

def spr_select(wall, S, s, w):
    """Indices of the samples within arc-length distance w of station s that are not separated from it by a curvature
    jump, and their signed distances; at a station on a jump, one selection per side."""
    L = wall.L; tol = 1e-9 * L; rel = lambda v: (v + L / 2) % L - L / 2
    dS = rel(S - s); ok = np.abs(dS) <= w
    on = [j for j in wall.joins if abs(rel(j - s)) <= tol]
    for j in wall.joins:
        dj = rel(j - s)
        if dj > tol: ok &= ~(dS > dj)
        elif dj < -tol: ok &= ~(dS < dj)
    if on:
        return [(np.flatnonzero(ok & (dS >= -tol)), dS), (np.flatnonzero(ok & (dS <= tol)), dS)]
    return [(np.flatnonzero(ok), dS)]

def spr_fit(x, y, f, deg_x=2, deg_y=2):
    A = np.column_stack([x ** i * y ** j for i in range(deg_x + 1) for j in range(deg_y + 1)])
    c, *_ = np.linalg.lstsq(A, f, rcond=None)
    return c.reshape(deg_x + 1, deg_y + 1)            # c[i, j] multiplies x^i y^j; at x = 0 only c[0, :] remains

def spr_outputs(wall, t, stations, wall_s_nodes, lin, gnd, window=3.5):
    """Recovered lining N, M, V (sections along the local normal, fitted field integrated over the thickness) and
    ground-side wall hoop stress at the stations. The patch half-width is window x the local wall element length."""
    ws = np.sort(np.asarray(wall_s_nodes)); L = wall.L
    def h_local(s):
        k = int(np.searchsorted(ws, s % L)); a = ws[(k - 1) % len(ws)]; b = ws[k % len(ws)]
        return 2 * ((b - a) % L or L)                   # wall nodes include the mid-side nodes
    gy, gwt = np.polynomial.legendre.leggauss(6); gy = gy / 2; gwt = gwt / 2   # on y in [-1/2, 1/2]
    out = []
    for s in stations:
        w = window * h_local(s); rec = dict(s=s)
        if t > 0:
            S, Dd, Ftt, Ftn = lin; vals = []
            for idx, dS in spr_select(wall, S, s, w):
                x = dS[idx] / w; y = (Dd[idx] + t / 2) / t
                ctt = spr_fit(x, y, Ftt[idx], 2, 3)[0]; ctn = spr_fit(x, y, Ftn[idx], 2, 3)[0]
                ptt = sum(ctt[j] * gy ** j for j in range(len(ctt))); ptn = sum(ctn[j] * gy ** j for j in range(len(ctn)))
                vals.append((t * np.sum(gwt * ptt), t * t * np.sum(gwt * ptt * gy), t * np.sum(gwt * ptn), len(idx)))
            rec.update(N_spr=float(np.mean([v[0] for v in vals])), M_spr=float(np.mean([v[1] for v in vals])),
                       V_spr=float(np.mean([v[2] for v in vals])), spr_points_lining=int(min(v[3] for v in vals)))
        S, Dd, Ftt, _ = gnd; vals = []
        for idx, dS in spr_select(wall, S, s, w):
            idx = idx[Dd[idx] <= w]
            vals.append((spr_fit(dS[idx] / w, Dd[idx] / w, Ftt[idx], 2, 2)[0, 0], len(idx)))
        rec.update(hoop_spr=float(np.mean([v[0] for v in vals])), spr_points_ground=int(min(v[1] for v in vals)), window=w)
        out.append(rec)
    return out

def main(case_path, out_path):
    case = json.load(open(case_path)); t0 = time.time()
    sh = case['shape']; c = tuple(sh['center'])
    wall = horseshoe(c, sh['r'], sh['depth'], sh['Ri'], sh['rc']) if sh['type'] == 'horseshoe' else \
        rounded_rectangle(c, sh['a'], sh['b'], sh['rf']) if sh['type'] == 'rounded_rectangle' else circle(c, sh['R'])
    t = case['tl']; m = case['mesh']
    post = os.environ.get('INDEP_POST') == '1' and os.path.exists(out_path.replace('.json', '.npz'))
    if post:      # re-evaluate a saved solution (no new mesh or solve)
        z = np.load(out_path.replace('.json', '.npz')); X, Es, El, outer = z['X'], z['Es'], z['El'], z['outer']
    else:
        X, Es, El, outer = build_mesh(wall, t, case['R_out'], case['center'], m['h_wall'], m['h_join'], m['h_far'])
    soil = case['soil']; liner = case['liner']; S = case['stress']; G = soil['G']; nu = soil['nu']
    E = 2 * G * (1 + nu)
    def ubc(x, y):
        sx, sy, txy = S
        exx = (1 + nu) / E * ((1 - nu) * sx - nu * sy); eyy = (1 + nu) / E * ((1 - nu) * sy - nu * sx); exy = txy / (2 * G)
        return exx * x + exy * y, exy * x + eyy * y
    if post:
        global PSCALE
        u = z['u']; PSCALE = float(z['pscale']); undrained = soil['nu'] >= 0.5 - 1e-14
        bub, pre = (z['bub'], z['pre']) if undrained else (None, None)
        old = json.load(open(out_path))
        info = {k: old[k] for k in ('dofs', 'solve_s', 'residual', 'undrained', 'ground_element')}; info['post_only'] = True
    else:
        u, (bub, pre), info = solve(X, Es, El, outer, soil, liner, ubc)
    undrained = info['undrained']
    if case.get('save_solution') and not post:
        np.savez_compressed(out_path.replace('.json', '.npz'), X=X, Es=Es, El=El, outer=outer, u=u,
                            bub=bub if undrained else np.zeros((0, 2), int), pre=pre if undrained else np.zeros((0, 3), int), pscale=PSCALE)
    Ds = np.array([[2 * G, 0, 0], [0, 2 * G, 0], [0, 0, G]]) if undrained else Dmat(E, nu); Dl = Dmat(liner['E'], liner['nu'])
    def ex(e):
        return (bub[e], pre[e]) if undrained else None
    locL = Locator(X, El) if t > 0 else None; locS = Locator(X, Es)
    gx, gw = np.polynomial.legendre.leggauss(4); nsub = 40
    stations = case['stations']; rows = []
    for s in stations:
        (pm, tt, n) = wall.at(s, -t / 2); tt = np.array(tt); n = np.array(n); pm = np.array(pm)
        Nn = Mm = Vv = 0.0
        if t > 0:
            for k in range(nsub):
                lo = -t / 2 + t * k / nsub; hi = lo + t / nsub
                for z, w in zip(gx, gw):
                    zz = (lo + hi) / 2 + (hi - lo) / 2 * z; p = pm + zz * n
                    hits = locL.find(p)
                    assert hits, f'section point outside the lining at s={s}'
                    vals = [stress_at(X, El[e], u, xi, Dl)[0] for e, xi in hits]; sig = sum(vals) / len(vals)
                    st = tt @ sig @ tt; ds = w * (hi - lo) / 2
                    Nn += st * ds; Mm += st * zz * ds; Vv += tt @ sig @ n * ds
        (pw, tw, nw) = wall.at(s, 0.0); pw = np.array(pw); tw = np.array(tw)
        hits = locS.find(pw, tol=1e-7)
        assert hits, f'wall point not found at s={s}'
        res_ = [stress_at(X, Es[e], u, xi, Ds, ex(e)) for e, xi in hits]; sig = sum(r_[0] for r_ in res_) / len(res_)
        pw_ = sum(r_[2] for r_ in res_) / len(res_)
        rows.append(dict(s=s, x=pm[0], y=pm[1], N=Nn, M=Mm, V=Vv, hoop=tw @ sig @ tw, p=pw_, nhits=len(hits)))
    # patch recovery of the lining forces and the wall hoop stress (sampled at the element quadrature points)
    t1 = time.time()
    proj = [wall.project((float(q[0]), float(q[1]))) for q in X]
    wall_nodes = [pq[0] for pq in proj if abs(pq[1]) < 1e-9]
    cen_d = lambda E_, e: wall.project(tuple(float(v) for v in X[E_[e]].mean(axis=0)))[1]
    lin = quadrature_data(X, El, u, Dl, wall) if t > 0 else None
    gnd = quadrature_data(X, Es, u, Ds, wall, extra=ex, keep=lambda e: cen_d(Es, e) < 0.1)
    spr = spr_outputs(wall, t, stations, wall_nodes, lin, gnd, window=float(os.environ.get('INDEP_SPR_WINDOW', '3.5')))
    for r_, q_ in zip(rows, spr):
        assert abs(r_['s'] - q_['s']) < 1e-12; r_.update({k: v for k, v in q_.items() if k != 's'})
    info['spr_s'] = time.time() - t1
    chords = []
    if case.get('angles'):
        cen = np.array(case['chord_center'])
        SS = np.linspace(0, wall.L, 4001); PTS = [wall.at(x, -t)[0] for x in SS]
        def hit(e):
            # intrados (offset -t) point where the ray from cen in direction e meets it: bisection on s
            ss = SS
            f = [e[0] * (q[1] - cen[1]) - e[1] * (q[0] - cen[0]) for q in PTS]
            for i in range(len(ss) - 1):
                if f[i] == 0 or f[i] * f[i + 1] < 0:
                    a_, b_ = ss[i], ss[i + 1]
                    if np.dot(np.array(wall.at((a_ + b_) / 2, -t)[0]) - cen, e) <= 0: continue
                    for _ in range(80):
                        mid = (a_ + b_) / 2; fm = np.cross(e, np.array(wall.at(mid, -t)[0]) - cen)
                        (a_, b_) = (a_, mid) if fm * np.cross(e, np.array(wall.at(a_, -t)[0]) - cen) <= 0 else (mid, b_)
                    p = np.array(wall.at((a_ + b_) / 2, -t)[0])
                    hs = (locL if t > 0 else locS).find(p, tol=1e-6)
                    assert hs, 'intrados point not found'
                    EE = El if t > 0 else Es
                    U = sum(stress_at(X, EE[e_], u, xi, Dl if t > 0 else Ds, None if t > 0 else ex(e_))[1] for e_, xi in hs) / len(hs)
                    return U
            raise RuntimeError('chord does not meet the intrados')
        for th in case['angles']:
            e = np.array([math.cos(th), math.sin(th)])
            chords.append(dict(theta=th, delta_d=float((hit(e) - hit(-e)) @ e)))
    out = dict(case=case, rows=rows, chords=chords, nodes=int(X.shape[0]), triangles_soil=int(len(Es)), triangles_liner=int(len(El)),
               perimeter=wall.L, joins=wall.joins, elapsed_s=time.time() - t0, **info,
               scope='Independent plane-strain static FE: P2 displacement; ideal-undrained ground P2+bubble displacement with discontinuous pressure (see ground_element); own geometry, mesh and section integration')
    json.dump(out, open(out_path, 'w'), indent=1)

if __name__ == '__main__':
    main(sys.argv[1], sys.argv[2])
