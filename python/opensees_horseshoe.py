"""Static horseshoe comparison with OpenSees (Table 5 of the paper): lined horseshoe opening (static, plane strain,
drained soil, far-field shear and uniaxial stress) solved with OpenSees (OpenSeesPy, an independently maintained
structural/geotechnical FE program) on an independent mapped mesh of 9-node quadrilaterals (quad9n) for the soil
and the lining. The geometry is rebuilt here from its definition (crown radius r, depth, invert radius Ri, fillet
radius rc, straight side walls, area of the R = 2 m circle); no PoroWave mesh, code or result enters the model.
Lining thrust N and moment M are free-body section resultants on the through-thickness node lines (mean of the
two adjacent element columns), interpolated to the wall stations of the PoroWave result files.

Usage: python opensees_horseshoe.py <dir with indep_hs_drained_{shear,uniaxial}.csv> <out.json> [levels, e.g. 1,2]
"""
import json
import sys
import time
from importlib.metadata import version

import numpy as np
import openseespy.opensees as ops

G, NU = 1e7, 0.3                    # soil (drained)
EL, NUL, TL = 100 * 2 * G * (1 + NU), 0.2, 0.1   # lining
S0, R_OUT, H = 1e5, 20.0, 4.0
LOADS = {"shear": (0.0, 0.0, S0), "uniaxial": (0.0, -S0, 0.0)}


# ---------------------------------------------------------------- geometry (unit crown radius, then scaled)
def horseshoe_pieces(r=1.0, depth=1.0, Ri=3.0, rc=0.25):
    """Pieces (CCW from the right springline): ('arc', centre, radius, a0, a1) or ('line', p0, p1)."""
    ci = np.array([0.0, -depth + Ri])
    cf = np.array([r - rc, ci[1] - np.sqrt((Ri - rc) ** 2 - (r - rc) ** 2)])
    beta = np.arctan2(cf[1] - ci[1], cf[0] - ci[0])            # right invert-fillet tangency direction
    bl = np.pi - beta                                          # left (mirror)
    return [("arc", np.array([0.0, 0.0]), r, 0.0, np.pi),
            ("line", np.array([-r, 0.0]), np.array([-r, cf[1]])),
            ("arc", np.array([-cf[0], cf[1]]), rc, np.pi, bl + 2 * np.pi if bl < 0 else bl),
            ("arc", ci, Ri, (bl + 2 * np.pi) % (2 * np.pi), (beta + 2 * np.pi) % (2 * np.pi)),
            ("arc", cf, rc, (beta + 2 * np.pi) % (2 * np.pi), 2 * np.pi),
            ("line", np.array([r, cf[1]]), np.array([r, 0.0]))]


def piece_len(p):
    return abs(p[4] - p[3]) * p[2] if p[0] == "arc" else np.linalg.norm(p[2] - p[1])


def piece_eval(p, u):
    """Point and unit tangent at fraction u of the piece."""
    if p[0] == "arc":
        a = p[3] + u * (p[4] - p[3])
        x = p[1] + p[2] * np.array([np.cos(a), np.sin(a)])
        t = np.array([-np.sin(a), np.cos(a)]) * np.sign(p[4] - p[3])
    else:
        x = p[1] + u * (p[2] - p[1]); t = (p[2] - p[1]) / np.linalg.norm(p[2] - p[1])
    return x, t


def scaled_geometry():
    unit = horseshoe_pieces()
    pts = np.array([piece_eval(p, u)[0] for p in unit for u in np.linspace(0, 1, 20001)[:-1]])
    x, y = pts[:, 0], pts[:, 1]; xn, yn = np.roll(x, -1), np.roll(y, -1)
    cr = x * yn - xn * y; area = 0.5 * cr.sum()
    cy_u = ((y + yn) * cr).sum() / (6 * area)
    r = np.sqrt(np.pi * 2.0 ** 2 / area)
    centre = np.array([0.0, -H - r * cy_u])                     # crown centre; centroid at depth H
    pieces = []
    for p in unit:
        if p[0] == "arc":
            pieces.append(("arc", centre + r * p[1], r * p[2], p[3], p[4]))
        else:
            pieces.append(("line", centre + r * p[1], centre + r * p[2]))
    return pieces, {"unit_area": area, "r": r, "crown_centre": centre.tolist(), "centroid_y_unit": cy_u}


# ---------------------------------------------------------------- mesh
def wall_samples(pieces, h):
    """Arc-length samples (element corners and mid nodes) with element edges at every join."""
    s, X, T = [], [], []
    s0 = 0.0
    for p in pieces:
        L = piece_len(p); n = max(2, int(np.ceil(L / h)))
        for j in range(2 * n):
            u = j / (2 * n); x, t = piece_eval(p, u)
            s.append(s0 + u * L); X.append(x); T.append(t)
        s0 += L
    return np.array(s), np.array(X), np.array(T), s0


def graded(first, growth, total):
    """Element edge offsets 0..total with geometric growth (last layer adjusted)."""
    e = [0.0]; h = first
    while e[-1] + h < total * (1 - 1e-9):
        e.append(e[-1] + h); h *= growth
    if total - e[-1] < 0.5 * (e[-1] - e[-2]):
        e[-1] = total
    else:
        e.append(total)
    return np.array(e)


def with_mid(e):
    out = []
    for a, b in zip(e[:-1], e[1:]):
        out += [a, 0.5 * (a + b)]
    return np.array(out + [e[-1]])


def build_mesh(pieces, level):
    h = 0.04 / level
    s, Xw, Tw, L = wall_samples(pieces, h)
    Nw = np.stack([Tw[:, 1], -Tw[:, 0]], axis=1)                # outward (into the soil) for CCW traversal
    nl = 4 * level
    liner = with_mid(np.linspace(-TL, 0.0, nl + 1))           # offsets along the normal (negative: inside)
    band = with_mid(graded(0.01 / level, 1.0 + 0.15 / level, 0.4))
    xmin, ymin = Xw.min(axis=0); xmax, ymax = Xw.max(axis=0)
    c = np.array([(xmin + xmax) / 2, (ymin + ymax) / 2])
    B = Xw + 0.4 * Nw                                         # band outer curve
    dirs = (B - c) / np.linalg.norm(B - c, axis=1)[:, None]
    C = c + R_OUT * dirs
    # geometric spacing on the rays: map t in [0,1] to distance from B (first layer ~ last band layer)
    dist = np.linalg.norm(C - B, axis=1)
    lines = [Xw + d * Nw for d in liner] + [Xw + d * Nw for d in band[1:]]
    nb = len(lines) - 1                                        # index of the band outer line
    # ray offsets: geometric from the band edge
    gr = graded(0.03 / level, 1.0 + 0.18 / level, float(dist.max()))
    gr = gr / gr[-1]
    for t in with_mid(gr)[1:]:
        lines.append(B + t * (C - B))
    X = np.stack(lines, axis=1)                                # (M around, K radial, 2)
    return dict(s=s, L=L, X=X, nliner=len(liner), Nw=Nw, Tw=Tw, Xw=Xw, centre_box=c.tolist(), radial=X.shape[1])


def farfield(x, y, stress):
    sx, sy, txy = stress; E = 2 * G * (1 + NU)
    exx = (1 + NU) / E * ((1 - NU) * sx - NU * sy); eyy = (1 + NU) / E * ((1 - NU) * sy - NU * sx); exy = txy / (2 * G)
    return exx * x + exy * y, exy * x + eyy * y


def solve(mesh, stress):
    ops.wipe(); ops.model("basic", "-ndm", 2, "-ndf", 2)
    X = mesh["X"]; M, K = X.shape[0], X.shape[1]
    tag = lambda i, k: (i % M) * K + k + 1
    for i in range(M):
        for k in range(K):
            ops.node(tag(i, k), *X[i, k])
    ops.nDMaterial("ElasticIsotropic", 1, 2 * G * (1 + NU), NU)
    ops.nDMaterial("ElasticIsotropic", 2, EL, NUL)
    eles = {}
    et = 0
    for i in range(0, M, 2):
        for k in range(0, K - 1, 2):
            et += 1
            n = [tag(i, k), tag(i, k + 2), tag(i + 2, k + 2), tag(i + 2, k),
                 tag(i, k + 1), tag(i + 1, k + 2), tag(i + 2, k + 1), tag(i + 1, k), tag(i + 1, k + 1)]
            mat = 2 if k + 2 <= mesh["nliner"] - 1 else 1
            ops.element("quad9n", et, *n, 1.0, "PlaneStrain", mat)
            eles[(i, k)] = (et, n)
    ops.timeSeries("Constant", 1); ops.pattern("Plain", 1, 1)
    for i in range(M):
        u = farfield(*X[i, K - 1], stress)
        ops.sp(tag(i, K - 1), 1, u[0]); ops.sp(tag(i, K - 1), 2, u[1])
    ops.constraints("Transformation"); ops.numberer("RCM"); ops.system("UmfPack")
    ops.algorithm("Linear"); ops.integrator("LoadControl", 1.0); ops.analysis("Static")
    t0 = time.time(); ok = ops.analyze(1); secs = time.time() - t0
    if ok != 0:
        raise RuntimeError("OpenSees analysis failed")
    # free-body section resultants at the element-column boundaries i = 0, 2, 4, ... (lining rows k < nliner)
    nlin = mesh["nliner"]
    Nsec, Msec, Vsec, ssec = [], [], [], []
    for i in range(0, M, 2):
        cut = [tag(i, k) for k in range(nlin)]
        Ta = np.zeros((nlin, 2)); Tb = np.zeros((nlin, 2))
        for k in range(0, nlin - 1, 2):
            for (col, acc) in ((i, Ta), ((i - 2) % M, Tb)):
                et_, n = eles[(col, k)]
                f = np.array(ops.eleResponse(et_, "forces")).reshape(9, 2)
                for a, nd in enumerate(n):
                    if nd in cut:
                        acc[cut.index(nd)] += f[a]
        Tcut = 0.5 * (Ta - Tb)                                  # force on the part after the cut from the part before
        t = mesh["Tw"][i]; nrm = mesh["Nw"][i]
        xs = np.array([ops.nodeCoord(c) for c in cut]); xm = mesh["Xw"][i] - 0.5 * TL * nrm
        Fx, Fy = Tcut.sum(axis=0)
        Nsec.append(-(Fx * t[0] + Fy * t[1]))                   # tension positive
        Vsec.append(-(Fx * nrm[0] + Fy * nrm[1]))
        Msec.append(-np.sum((xs[:, 0] - xm[0]) * Tcut[:, 1] - (xs[:, 1] - xm[1]) * Tcut[:, 0]))
        ssec.append(mesh["s"][i])
    return np.array(ssec), np.array(Nsec), np.array(Msec), np.array(Vsec), secs, len(ops.getNodeTags()) * 2


def interp_periodic(s, v, L, sq):
    s2 = np.concatenate([s - L, s, s + L]); v2 = np.concatenate([v, v, v])
    return np.interp(sq, s2, v2)


def main(csvdir, dst, levels):
    pieces, geo = scaled_geometry()
    res = {"opensees_version": ops.version(), "openseespy_version": version("openseespy"), "geometry": geo,
           "element": "quad9n (9-node Lagrangian, plane strain)", "R_out": R_OUT, "levels": {}}
    for lev in levels:
        mesh = build_mesh(pieces, lev)
        res["levels"][str(lev)] = {"perimeter": mesh["L"], "nodes_around": mesh["X"].shape[0], "radial_lines": mesh["radial"]}
        for load, stress in LOADS.items():
            s, N, Mm, V, secs, ndof = solve(mesh, stress)
            pw = np.genfromtxt(f"{csvdir}/indep_hs_drained_{load}.csv", delimiter=",", names=True)
            sq = pw["s_wall"]
            Ni = interp_periodic(s, N, mesh["L"], sq); Mi = interp_periodic(s, Mm, mesh["L"], sq)
            # sign conventions, fixed by definition: N tension positive in both programs; M = sum(eta sigma_tt dA)
            # about the mid-surface with eta toward the ground (Msec of solve), i.e. positive for tension on the
            # ground-side fibre, the convention of PoroWave (src/postprocess.jl) and of the in-house code.
            # M_sign_alignment is kept in the output and is +1 by definition.
            sgn = 1.0
            rel = lambda a, b: float(np.max(np.abs(a - b)) / np.max(np.abs(b)))
            res["levels"][str(lev)][load] = {
                "dofs": ndof, "solve_s": secs, "M_sign_alignment": sgn,
                "N_diff_over_peak_vs_PoroWave": rel(Ni, pw["N_PW"]), "M_diff_over_peak_vs_PoroWave": rel(Mi, pw["M_PW"]),
                "N_diff_over_peak_vs_inhouse": rel(Ni, pw["N_ind"]), "M_diff_over_peak_vs_inhouse": rel(Mi, pw["M_ind"]),
                "N_peak_OS": float(np.max(np.abs(Ni))), "N_peak_PW": float(np.max(np.abs(pw["N_PW"]))),
                "M_peak_OS": float(np.max(np.abs(Mi))), "M_peak_PW": float(np.max(np.abs(pw["M_PW"]))),
                "s": sq.tolist(), "N_OS": Ni.tolist(), "M_OS": Mi.tolist(), "N_PW": pw["N_PW"].tolist(), "M_PW": pw["M_PW"].tolist()}
            r = res["levels"][str(lev)][load]
            print(f"level {lev} {load}: dofs {ndof}, solve {secs:.1f} s, perimeter {mesh['L']:.6f}; |N| OS {r['N_peak_OS']:.1f} PW {r['N_peak_PW']:.1f}, "
                  f"|M| OS {r['M_peak_OS']:.2f} PW {r['M_peak_PW']:.2f}; diff/peak N {r['N_diff_over_peak_vs_PoroWave']:.4f} "
                  f"M {r['M_diff_over_peak_vs_PoroWave']:.4f} (M sign {sgn:+.0f})", flush=True)
    json.dump(res, open(dst, "w"), indent=1)


if __name__ == "__main__":
    lv = [int(v) for v in sys.argv[3].split(",")] if len(sys.argv) > 3 else [1, 2]
    main(sys.argv[1], sys.argv[2], lv)
