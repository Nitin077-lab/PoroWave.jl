"""Convergence of the pyStrata equivalent-linear iteration measured directly (revision R1 audit): G/Gmax after a
capped number of iterations (tolerance 0, so only the cap stops it) against 200 iterations; same profile and input as
python/pystrata_compare.py. Usage: python pystrata_iters.py column_export.json"""
import copy, json, sys
import numpy as np
import pystrata
G_STD = 9.80665
d = json.load(open(sys.argv[1]))
yl = np.array(d["ylines"]); thick = yl[:-1] - yl[1:]
rho = d["rho_sat"]; vs = d["Vs"]; unit_wt = rho * G_STD / 1000.0; dar = d["darendeli"]
strains = np.logspace(-7, -1, 301)
layers = [pystrata.site.Layer(pystrata.site.DarendeliSoilType(unit_wt=unit_wt, plas_index=dar["PI"], ocr=dar["OCR"],
          stress_mean=s / 1000.0, freq=dar["freq"], num_cycles=dar["N"], strains=strains), float(h), vs)
          for h, s in zip(thick, d["sigma_m_Pa"])]
layers.append(pystrata.site.Layer(pystrata.site.SoilType("Base", unit_wt, None, 0.0), 0, vs))
def run(key, maxit, tol=0.0):
    motion = pystrata.motion.TimeSeriesMotion("m", key, d["dt"], np.array(d[key]["outcrop_acc"]) / G_STD)
    prof = pystrata.site.Profile(copy.deepcopy(layers))
    calc = pystrata.propagation.EquivalentLinearCalculator(strain_ratio=d["Rgamma"], tolerance=tol, max_iterations=maxit)
    calc(motion, prof, prof.location("outcrop", index=-1))
    return np.array([l.shear_mod_reduc for l in prof[:-1]])
for key in ("0.1g", "0.4g"):
    ref = run(key, 200); pw = np.array(d[key]["GG"])
    print(key, "PoroWave vs pyStrata(200 it) max rel G/Gmax %.4f %%" % (100 * np.max(np.abs(pw - ref) / ref)))
    for k in (2, 4, 8, 15, 30, 60):
        print("   %3d it: max rel change to 200 it %.2e" % (k, np.max(np.abs(run(key, k) - ref) / ref)))
    for tol in (2.0, 0.1, 0.01):
        print("   tol %.2f %%: max rel diff to 200 it %.2e" % (tol, np.max(np.abs(run(key, 200, tol) - ref) / ref)))
