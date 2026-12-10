#!/usr/bin/env python
"""Gmsh (Python API) version of PoroWave's tunnel_mesh: half-space with a circular tunnel (optional bonded liner),
transfinite O-grid around the wall with the geometric wall grading (first element dr_wall, growth found as in
tunnel_mesh), square transition of half-side Ls, tensor-product blocks between the special lines of the DRM box
(a, d), the one-element DRM layer, the physical box (Lx, Ly) and the PML strips (Lpml, Npml elements).
Physical groups: 2-D "soil", "liner" (materials) and "interior", "layer", "exterior", "pml" (regions);
1-D "wall", "surface", "outer", "liner_inner", "liner_outer".

Differences from tunnel_mesh (same topology and element counts): the graded spans use a single geometric
progression fitted to the first and last element of tunnel_mesh's capped grading, and the midside / centre nodes of
interior elements are placed by Gmsh (chord midpoints) instead of on the geometric rays. Second-order nodes on the
wall and liner arcs lie on the circles.

Usage: make_tunnel_msh.py -o tunnel.msh --R 2 --h 4 --Nth 64 --a 20 --d 24 --Lx 40 --Ly 44 --Lpml 40 --Npml 10
       [--dr_wall R/200] [--tl 0 --Nl 4] [--hmax 5] [--gr 1.2] [--gout 1.25] [--Ls auto] [--q8] [--json]
Needs the gmsh pip package (python3 -m venv .venv_gmsh && .venv_gmsh/bin/pip install gmsh numpy).
"""
import argparse
import json
import math
import sys

import gmsh


# ---- tunnel_mesh's spacing rules (mesh.jl) ------------------------------------------------------------
def graded_steps(L, h0, g, hmax):
    """Spacings from x0 toward x1: first h0, growth g, cap hmax, scaled to fit L exactly."""
    if L <= 0:
        return []
    hs, tot, h = [], 0.0, min(h0, hmax)
    while tot < L - 0.5 * h:
        hs.append(h)
        tot += h
        h = min(h * g, hmax)
    if not hs:
        hs = [L]
    s = sum(hs)
    return [x * L / s for x in hs]


def geometric_fit(L, dr, gmax):
    """n elements over L with first size dr, growth found by bisection (<= gmax)."""
    if dr * 1.0001 >= L:
        return 1, 1.0
    n = math.ceil(math.log(1 + L * (gmax - 1) / dr) / math.log(gmax))

    def S(g):
        return n * dr if abs(g - 1) < 1e-12 else dr * (g ** n - 1) / (g - 1)

    lo, hi = 1.0, gmax
    if S(lo) >= L:
        return n, 1.0
    for _ in range(200):
        mid = 0.5 * (lo + hi)
        if S(mid) < L:
            lo = mid
        else:
            hi = mid
    return n, 0.5 * (lo + hi)


def progression(hs):
    """(numNodes, coef) of a Gmsh 'Progression' transfinite curve reproducing first/last size of hs."""
    n = len(hs)
    coef = (hs[-1] / hs[0]) ** (1.0 / (n - 1)) if n > 1 else 1.0
    return n + 1, coef


# ---- generator ----------------------------------------------------------------------------------------
def build(R, h, Nth, a, d, Lx, Ly, Lpml, Npml, dr_wall=None, tl=0.0, Nl=4, hmax=5.0, gr=1.2, gout=1.25,
          Ls=None, q8=False, out="tunnel.msh", verbose=False):
    assert Nth % 4 == 0 and R > 0
    Nside = Nth // 4
    if Ls is None:
        Ls = min(h, 2.5 * R)
    if Ls > h - 1e-9 * h:
        Ls = h
    touching = Ls == h
    if dr_wall is None:
        dr_wall = R / 200
    yc = -h
    h0 = 2 * Ls / Nside
    assert a > Ls and d > h + Ls and Lx > a and Ly > d

    # spans (ascending coordinate), each as a list of element sizes --------------------------------------
    s1 = graded_steps(a - Ls, h0, gout, hmax)
    hlx = s1[-1]
    s2 = graded_steps(Lx - a - hlx, hlx, gout, hmax)
    spx = [Lpml / Npml] * Npml
    right = [s1, [hlx], s2, spx]                                   # from Ls outward
    xb = [Ls, a, a + hlx, Lx, Lx + Lpml]
    xbreaks = [-x for x in reversed(xb)] + xb                        # 10 breakpoints
    xspans = [list(reversed(s)) for s in reversed(right)] + [[2 * Ls / Nside] * Nside] + right   # 9 spans

    b1 = graded_steps(d - (h + Ls), h0, gout, hmax)
    hly = b1[-1]
    b2 = graded_steps(Ly - d - hly, hly, gout, hmax)
    below = [b1, [hly], b2, [Lpml / Npml] * Npml]                  # from yc - Ls downward
    ybd = [yc - Ls, -d, -d - hly, -Ly, -Ly - Lpml]
    ybreaks = list(reversed(ybd)) + [yc + Ls]
    yspans = [list(reversed(s)) for s in reversed(below)] + [[2 * Ls / Nside] * Nside]
    if not touching:
        st = graded_steps(-(yc + Ls), h0, gout, hmax)
        ybreaks.append(0.0)
        yspans.append(st)
    nx, ny = len(xspans), len(yspans)
    isq_x, isq_y = 4, 4                                              # the square block

    gmsh.initialize()
    gmsh.option.setNumber("General.Terminal", 1 if verbose else 0)
    gmsh.option.setNumber("General.Verbosity", 2)
    gmsh.model.add("tunnel")
    geo = gmsh.model.geo

    # points and lines of the tensor grid -----------------------------------------------------------------
    P = [[geo.addPoint(x, y, 0.0) for y in ybreaks] for x in xbreaks]
    H = [[geo.addLine(P[i][j], P[i + 1][j]) for j in range(ny + 1)] for i in range(nx)]
    V = [[geo.addLine(P[i][j], P[i][j + 1]) for j in range(ny)] for i in range(nx + 1)]
    for i in range(nx):
        nn, coef = progression(xspans[i])
        for j in range(ny + 1):
            geo.mesh.setTransfiniteCurve(H[i][j], nn, "Progression", coef)
    for j in range(ny):
        nn, coef = progression(yspans[j])
        for i in range(nx + 1):
            geo.mesh.setTransfiniteCurve(V[i][j], nn, "Progression", coef)

    def region_of(i, j):
        if i in (0, nx - 1) or j == 0:
            return "pml"
        if 3 <= i <= 5 and j >= 3:
            return "interior"
        if 2 <= i <= 6 and j >= 2:
            return "layer"
        return "exterior"

    surfaces = {"soil": [], "liner": []}
    regions = {"interior": [], "layer": [], "exterior": [], "pml": []}
    for i in range(nx):
        for j in range(ny):
            if i == isq_x and j == isq_y:
                continue
            loop = geo.addCurveLoop([H[i][j], V[i + 1][j], -H[i][j + 1], -V[i][j]])
            s = geo.addPlaneSurface([loop])
            geo.mesh.setTransfiniteSurface(s)
            geo.mesh.setRecombine(2, s)
            surfaces["soil"].append(s)
            regions[region_of(i, j)].append(s)

    # O-grid --------------------------------------------------------------------------------------------
    C = geo.addPoint(0.0, yc, 0.0)
    th = [-math.pi / 4 + k * math.pi / 2 for k in range(4)]
    Q = [geo.addPoint(R * math.cos(t), yc + R * math.sin(t), 0.0) for t in th]
    SC = [P[5][isq_y], P[5][isq_y + 1], P[4][isq_y + 1], P[4][isq_y]]          # square corners, CCW from (Ls, yc-Ls)
    side = [V[5][isq_y], -H[4][isq_y + 1], -V[4][isq_y], H[4][isq_y]]          # square sides SC[k] -> SC[k+1]
    A = [geo.addCircleArc(Q[k], C, Q[(k + 1) % 4]) for k in range(4)]
    rays = [geo.addLine(Q[k], SC[k]) for k in range(4)]
    Nr, gR = geometric_fit(Ls - R, dr_wall, gr)
    for k in range(4):
        geo.mesh.setTransfiniteCurve(A[k], Nside + 1)
        geo.mesh.setTransfiniteCurve(rays[k], Nr + 1, "Progression", gR)
    for k in range(4):
        loop = geo.addCurveLoop([rays[k], side[k], -rays[(k + 1) % 4], -A[k]])
        s = geo.addPlaneSurface([loop])
        geo.mesh.setTransfiniteSurface(s)
        geo.mesh.setRecombine(2, s)
        surfaces["soil"].append(s)
        regions["interior"].append(s)

    # liner ---------------------------------------------------------------------------------------------
    Ai = []
    if tl > 0:
        Qi = [geo.addPoint((R - tl) * math.cos(t), yc + (R - tl) * math.sin(t), 0.0) for t in th]
        Ai = [geo.addCircleArc(Qi[k], C, Qi[(k + 1) % 4]) for k in range(4)]
        Mr = [geo.addLine(Qi[k], Q[k]) for k in range(4)]
        for k in range(4):
            geo.mesh.setTransfiniteCurve(Ai[k], Nside + 1)
            geo.mesh.setTransfiniteCurve(Mr[k], Nl + 1)
        for k in range(4):
            loop = geo.addCurveLoop([Mr[k], A[k], -Mr[(k + 1) % 4], -Ai[k]])
            s = geo.addPlaneSurface([loop])
            geo.mesh.setTransfiniteSurface(s)
            geo.mesh.setRecombine(2, s)
            surfaces["liner"].append(s)
            regions["interior"].append(s)

    geo.synchronize()

    # physical groups -----------------------------------------------------------------------------------
    for name, ss in surfaces.items():
        if ss:
            gmsh.model.addPhysicalGroup(2, ss, name=name)
    for name, ss in regions.items():
        if ss:
            gmsh.model.addPhysicalGroup(2, ss, name=name)
    gmsh.model.addPhysicalGroup(1, A, name="wall")
    if tl > 0:
        gmsh.model.addPhysicalGroup(1, Ai, name="liner_inner")
        gmsh.model.addPhysicalGroup(1, A, name="liner_outer")
    gmsh.model.addPhysicalGroup(1, [H[i][ny] for i in range(nx)], name="surface")
    outer = [V[0][j] for j in range(ny)] + [V[nx][j] for j in range(ny)] + [H[i][0] for i in range(nx)]
    gmsh.model.addPhysicalGroup(1, outer, name="outer")

    # mesh ----------------------------------------------------------------------------------------------
    gmsh.option.setNumber("Mesh.ElementOrder", 2)
    gmsh.option.setNumber("Mesh.SecondOrderIncomplete", 1 if q8 else 0)
    gmsh.option.setNumber("Mesh.SecondOrderLinear", 0)       # arc midside nodes on the circle
    gmsh.option.setNumber("Mesh.MshFileVersion", 4.1)
    gmsh.option.setNumber("Mesh.Binary", 0)
    gmsh.model.mesh.generate(2)
    # Gmsh's numerical arc parametrization can move nominally uniform nodes by
    # a few nanoradians. Enforce the requested analytical circular grid before
    # any solve/export, from geometry alone (never from field comparisons).
    # Keep the rest of the independent transfinite mesh unchanged.
    arc_position_changes = {}
    for name, curves, radius in (("wall", A, R), ("liner_inner", Ai, R-tl)):
        if not curves:
            continue
        tags = set()
        for curve in curves:
            tags.update(int(t) for t in gmsh.model.mesh.getNodes(1, curve, includeBoundary=True)[0])
        if len(tags) != 2*Nth:
            raise ValueError("Unexpected circular boundary node coverage: " + name)
        indices = set(); maximum_change = 0.0
        for tag in tags:
            xyz, _, _, _ = gmsh.model.mesh.getNode(tag)
            angle = math.atan2(xyz[1]-yc, xyz[0])
            j = round((angle+math.pi/4)/(math.pi/Nth)) % (2*Nth)
            if j in indices:
                raise ValueError("Duplicate prescribed angular node: " + name)
            indices.add(j)
            theta = -math.pi/4 + j*math.pi/Nth
            exact = [radius*math.cos(theta), yc+radius*math.sin(theta), 0.0]
            change = math.hypot(xyz[0]-exact[0], xyz[1]-exact[1])
            if change > 1e-7*radius:
                raise ValueError("Arc discrepancy exceeds geometry-only roundoff guard")
            maximum_change = max(maximum_change, change)
            gmsh.model.mesh.setNode(tag, exact, [])
        arc_position_changes[name] = maximum_change
    etypes, etags, _ = gmsh.model.mesh.getElements(2)
    counts = {int(t): len(tags) for t, tags in zip(etypes, etags)}
    gmsh.write(out)
    ntot = sum(counts.values())
    info = dict(out=out, R=R, h=h, Nth=Nth, Ls=Ls, touching=touching, Nr=Nr, gR=gR, dr_wall=dr_wall, tl=tl, Nl=Nl,
                arc_position_changes=arc_position_changes, a=a, d=d, Lx=Lx, Ly=Ly, Lpml=Lpml, Npml=Npml, hlx=hlx, hly=hly, xlines=len(xbreaks), nx_el=sum(len(s) for s in xspans),
                ny_el=sum(len(s) for s in yspans), element_types=counts, elements=ntot, nodes=len(gmsh.model.mesh.getNodes()[0]))
    gmsh.finalize()
    return info


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("-o", "--out", default="tunnel.msh")
    for name, default in (("R", 2.0), ("h", 4.0), ("a", 20.0), ("d", 24.0), ("Lx", 40.0), ("Ly", 44.0), ("Lpml", 40.0),
                          ("hmax", 5.0), ("gr", 1.2), ("gout", 1.25), ("tl", 0.0)):
        ap.add_argument("--" + name, type=float, default=default)
    ap.add_argument("--dr_wall", type=float, default=None)
    ap.add_argument("--Ls", type=float, default=None)
    ap.add_argument("--Nth", type=int, default=64)
    ap.add_argument("--Npml", type=int, default=10)
    ap.add_argument("--Nl", type=int, default=4)
    ap.add_argument("--q8", action="store_true", help="8-node quads (type 16) for the UWQ8 / ElasticQ8R path")
    ap.add_argument("--json", action="store_true", help="print the mesh summary as JSON")
    ap.add_argument("-v", "--verbose", action="store_true")
    args = ap.parse_args(argv)
    info = build(args.R, args.h, args.Nth, args.a, args.d, args.Lx, args.Ly, args.Lpml, args.Npml, dr_wall=args.dr_wall,
                 tl=args.tl, Nl=args.Nl, hmax=args.hmax, gr=args.gr, gout=args.gout, Ls=args.Ls, q8=args.q8, out=args.out,
                 verbose=args.verbose)
    if args.json:
        print(json.dumps(info))
    else:
        print("wrote %s: %d elements %s, %d nodes" % (info["out"], info["elements"], info["element_types"], info["nodes"]))
    return 0


if __name__ == "__main__":
    sys.exit(main())
