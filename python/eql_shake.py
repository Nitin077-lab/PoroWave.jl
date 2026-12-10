"""Independent SHAKE-type total-stress equivalent-linear site response (verification reference for PoroWave EQL).

Written separately from the Julia code: numpy FFT (e^{+i w t} convention), Kramer (1996) transfer-matrix solution of
vertically propagating SH/SV waves in layered visco-elastic soil over an elastic half-space, SHAKE91 complex modulus
G* = G (1 - 2 xi^2 + 2 i xi sqrt(1 - xi^2)), Darendeli (2001) curves implemented from the published equations, effective
strain R_gamma * max|gamma(t)| at layer mid-depth.

Usage: python3 eql_shake.py input.json output.json
input: {"mode": "tf" | "eql", "h": [layer thicknesses, top first], "rho": rho_sat, "rho_f": rho_f, "Gmax": Gmax,
        "base": {"G": .., "rho": .., "xi": ..}, "fmax": .., "N": fft length, "dt": ..,
        "tf": {"G": [...], "xi": [...]}                                    (mode tf)
        "eql": {"acc": [outcrop acc, m/s^2], "PI":0, "OCR":1, "K0":0.5, "freq":1, "Ncyc":10, "Rgamma":.., "tol":0.02,
                "maxit":20, "taper": [hp1, hp2, lp1, lp2], "g": 9.81}  (mode eql)}
"""
import json
import sys
import numpy as np

PHI = [0.0352, 0.0010, 0.3246, 0.3483, 0.9190, 0.8005, 0.0129, -0.1069, -0.2889, 0.2919, 0.6329, -0.0057]
PA = 101325.0


def darendeli(PI, OCR, sigma_m, freq, ncyc):
    """Return functions (G/Gmax(gamma), xi(gamma)) with gamma a fraction."""
    s = sigma_m / PA
    gr = (PHI[0] + PHI[1] * PI * OCR ** PHI[2]) * s ** PHI[3]          # percent
    a = PHI[4]
    dmin = (PHI[5] + PHI[6] * PI * OCR ** PHI[7]) * s ** PHI[8] * (1.0 + PHI[9] * np.log(freq))
    b = PHI[10] + PHI[11] * np.log(ncyc)
    c1 = -1.1143 * a * a + 1.8618 * a + 0.2523
    c2 = 0.0805 * a * a - 0.0710 * a - 0.0095
    c3 = -0.0005 * a * a + 0.0002 * a + 0.0003

    def ggmax(gamma):
        g = abs(gamma) * 100.0
        return 1.0 / (1.0 + (g / gr) ** a)

    def damp(gamma):
        g = abs(gamma) * 100.0
        if g == 0.0:
            return dmin / 100.0
        x = g / gr
        if x < 1e-3:   # series of the Masing a=1 damping (cancellation-free)
            dm1 = 100.0 / np.pi * (2.0 * x / 3.0 - x * x / 3.0 + x ** 3 / 5.0)
        else:
            dm1 = 100.0 / np.pi * (4.0 * (g - gr * np.log((g + gr) / gr)) / (g * g / (g + gr)) - 2.0)
        dmas = c1 * dm1 + c2 * dm1 ** 2 + c3 * dm1 ** 3
        return (b * ggmax(gamma) ** 0.1 * dmas + dmin) / 100.0

    return ggmax, damp


def gstar(G, xi):
    return G * (1.0 - 2.0 * xi * xi + 2.0j * xi * np.sqrt(1.0 - xi * xi))


def kramer(freqs, h, G, xi, rho, base):
    """Surface/outcrop and mid-depth strain/outcrop transfer functions (e^{+iwt}, z downward)."""
    nl = len(h)
    Hs = np.zeros(len(freqs), complex)
    Hg = np.zeros((len(freqs), nl), complex)
    Gs = [gstar(G[i], xi[i]) for i in range(nl)] + [gstar(base["G"], base["xi"])]
    rhos = [rho] * nl + [base["rho"]]
    Vs = [np.sqrt(g / r) for g, r in zip(Gs, rhos)]
    for j, f in enumerate(freqs):
        w = 2.0 * np.pi * f
        A = 1.0 + 0j
        B = 1.0 + 0j
        AB = []
        for m in range(nl):
            k = w / Vs[m]
            al = rhos[m] * Vs[m] / (rhos[m + 1] * Vs[m + 1])
            AB.append((A, B, k))
            e = np.exp(1j * k * h[m])
            A, B = 0.5 * A * (1 + al) * e + 0.5 * B * (1 - al) / e, 0.5 * A * (1 - al) * e + 0.5 * B * (1 + al) / e
        out = 2.0 * A     # outcrop motion of the base half-space
        Hs[j] = 2.0 / out
        for m in range(nl):
            Am, Bm, k = AB[m]
            z = h[m] / 2.0
            Hg[j, m] = 1j * k * (Am * np.exp(1j * k * z) - Bm * np.exp(-1j * k * z)) / out
    return Hs, Hg


def taper(f, c):
    hp1, hp2, lp1, lp2 = c
    t = np.ones_like(f)
    t[f < hp1] = 0.0
    m = (f >= hp1) & (f < hp2)
    t[m] = 0.5 - 0.5 * np.cos(np.pi * (f[m] - hp1) / (hp2 - hp1))
    m = (f > lp1) & (f < lp2)
    t[m] = 0.5 + 0.5 * np.cos(np.pi * (f[m] - lp1) / (lp2 - lp1))
    t[f >= lp2] = 0.0
    return t


def run_eql(inp):
    h = np.array(inp["h"], float)
    nl = len(h)
    e = inp["eql"]
    rho, rhof, g = inp["rho"], inp["rho_f"], e.get("g", 9.81)
    zmid = np.cumsum(h) - h / 2.0
    sig = (1.0 + 2.0 * e["K0"]) / 3.0 * (rho - rhof) * g * zmid
    curves = [darendeli(e["PI"], e["OCR"], s, e["freq"], e["Ncyc"]) for s in sig]
    acc = np.array(e["acc"], float)
    N, dt = inp["N"], inp["dt"]
    X = np.fft.rfft(acc, n=N)
    f = np.fft.rfftfreq(N, dt)
    tp = taper(f, e["taper"])
    act = tp > 0
    w = 2.0 * np.pi * f
    Gmax = inp["Gmax"]
    GG = np.ones(nl)
    xi = np.array([c[1](0.0) for c in curves])
    hist = []
    for it in range(1, e["maxit"] + 1):
        Hs = np.zeros(len(f), complex)
        Hg = np.zeros((len(f), nl), complex)
        hs, hg = kramer(f[act], h, GG * Gmax, xi, rho, inp["base"])
        Hs[act] = hs
        Hg[act, :] = hg
        D = np.zeros(len(f), complex)
        D[act] = X[act] * tp[act] / (-w[act] ** 2)           # outcrop displacement spectrum
        gam = np.fft.irfft(Hg * D[:, None], n=N, axis=0)
        gmax = np.max(np.abs(gam), axis=0)
        gef = e["Rgamma"] * gmax
        GGn = np.array([curves[i][0](gef[i]) for i in range(nl)])
        xin = np.array([curves[i][1](gef[i]) for i in range(nl)])
        dG = float(np.max(np.abs(GGn - GG) / GG))
        dx = float(np.max(np.abs(xin - xi) / xi))
        hist.append({"iteration": it, "max_dG": dG, "max_dxi": dx})
        conv = dG < e["tol"] and dx < e["tol"]
        if conv:
            break
        GG, xi = GGn, xin
    A = np.zeros(len(f), complex)
    A[act] = X[act] * tp[act]
    sacc = np.fft.irfft(Hs * A, n=N)
    return {"converged": conv, "iterations": len(hist), "history": hist, "GG": GG.tolist(), "xi": xi.tolist(),
            "gamma_max": gmax.tolist(), "peak_surface_acc": float(np.max(np.abs(sacc))), "sigma_m": sig.tolist(),
            "surface_acc": sacc.tolist()}


def run_tf(inp):
    N, dt = inp["N"], inp["dt"]
    f = np.fft.rfftfreq(N, dt)
    sel = (f > 0) & (f <= inp["fmax"] + 1e-12)
    hs, hg = kramer(f[sel], np.array(inp["h"], float), np.array(inp["tf"]["G"], float),
                    np.array(inp["tf"]["xi"], float), inp["rho"], inp["base"])
    # convert to the e^{-i w t} convention of PoroWave by complex conjugation
    return {"f": f[sel].tolist(), "Hs": [[z.real, -z.imag] for z in hs],
            "Hg": [[[z.real, -z.imag] for z in row] for row in hg]}


if __name__ == "__main__":
    inp = json.load(open(sys.argv[1]))
    out = run_tf(inp) if inp["mode"] == "tf" else run_eql(inp)
    json.dump(out, open(sys.argv[2], "w"))
