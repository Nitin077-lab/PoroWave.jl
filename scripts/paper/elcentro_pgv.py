"""Revision R1-5: peak ground velocity of the processed (tapered, unscaled) El Centro NS record and the free-field
strain estimate PGV/Vs in the reference soil (G = 10 MPa, n = 0.35).
Run from the repository root: python3 scripts/paper/elcentro_pgv.py [examples/04_earthquake/elcentro_NS.dat]"""
import sys
import numpy as np
RECORD = sys.argv[1] if len(sys.argv) > 1 else "examples/04_earthquake/elcentro_NS.dat"
d = np.loadtxt(RECORD); t = d[:, 0]; a = d[:, 1] * 9.80665; dt = t[1] - t[0]; N = 4096
f = np.fft.rfftfreq(N, dt); A = np.fft.rfft(a, N)
def tap(f, hp=(0.05, 0.10), lp=(7.0, 8.0)):
    w = np.ones_like(f)
    w[f <= hp[0]] = 0; m = (f > hp[0]) & (f < hp[1]); w[m] = 0.5 - 0.5 * np.cos(np.pi * (f[m] - hp[0]) / (hp[1] - hp[0]))
    w[f >= lp[1]] = 0; m = (f > lp[0]) & (f < lp[1]); w[m] = 0.5 + 0.5 * np.cos(np.pi * (f[m] - lp[0]) / (lp[1] - lp[0]))
    return w
W = tap(f); ap = np.fft.irfft(A * W, N)
V = np.zeros_like(A); V[1:] = A[1:] * W[1:] / (1j * 2 * np.pi * f[1:]); v = np.fft.irfft(V, N)
G = 10e6; n = 0.35; rho = (1 - n) * 2650 + n * 1000; Vs = (G / rho) ** 0.5
print("PGA raw g", abs(a).max() / 9.80665, "PGA processed g", abs(ap).max() / 9.80665, "PGV processed m/s", abs(v).max())
print("rho_sat", rho, "Vs", Vs, "PGV/Vs %", 100 * abs(v).max() / Vs)
