"""Revision R1 (Dec 2026), reviewer 1 point 2: total-stress EQL soil column of PoroWave vs pyStrata (A. Kottke,
https://github.com/arkottke/pystrata), an established, independently maintained site-response program.

Input: column_export.json written by scripts/eql/column_export.jl (same rows, Vs, unit weight, sigma'_m, Darendeli
parameters, effective-strain ratio and processed outcrop motion). pyStrata uses its own Darendeli (2001)
implementation, its own wave propagation and its own iteration. Output: pystrata_compare.json.
Usage: python pystrata_compare.py column_export.json pystrata_compare.json
"""
import json
import sys
from importlib.metadata import version

import copy
import numpy as np
import pystrata

G_STD = 9.80665


def psa(acc, dt, periods, zeta=0.05, nfft=None):
    """5 % damped pseudo-spectral acceleration by exact frequency-domain SDOF response (same routine for both codes)."""
    n = nfft or int(2 ** np.ceil(np.log2(4 * len(acc))))
    A = np.fft.rfft(acc, n)
    w = 2 * np.pi * np.fft.rfftfreq(n, dt)
    out = []
    for T in periods:
        wn = 2 * np.pi / T
        H = -1.0 / (wn ** 2 - w ** 2 + 2j * zeta * wn * w)       # relative displacement / ground acceleration
        u = np.fft.irfft(A * H, n)[: len(acc)]
        out.append(wn ** 2 * np.max(np.abs(u)))
    return np.array(out)


def main(src, dst):
    d = json.load(open(src))
    yl = np.array(d["ylines"])
    thick = yl[:-1] - yl[1:]
    rho = d["rho_sat"]; vs = d["Vs"]
    grav = getattr(pystrata.site, "GRAVITY", G_STD)
    unit_wt = rho * grav / 1000.0                  # kN/m^3, so that pyStrata's density equals rho_sat
    dar = d["darendeli"]
    strains = np.logspace(-7, -1, 301)             # dense curve tables (decimal strain)
    layers = []
    for h, s in zip(thick, d["sigma_m_Pa"]):
        st = pystrata.site.DarendeliSoilType(unit_wt=unit_wt, plas_index=dar["PI"], ocr=dar["OCR"], stress_mean=s / 1000.0,
                                             freq=dar["freq"], num_cycles=dar["N"], strains=strains)
        layers.append(pystrata.site.Layer(st, float(h), vs))
    layers.append(pystrata.site.Layer(pystrata.site.SoilType("Base", unit_wt, None, 0.0), 0, vs))
    res = {"pystrata_version": version("pystrata"), "numpy_version": np.__version__, "layers": len(thick),
           "unit_wt_kN_m3": unit_wt, "Vs": vs, "Rgamma": d["Rgamma"]}
    periods = np.logspace(np.log10(0.05), np.log10(3.0), 60)
    for key in ("0.1g", "0.4g"):
        r = d[key]
        acc_g = np.array(r["outcrop_acc"]) / G_STD
        motion = pystrata.motion.TimeSeriesMotion("elcentro_ns_processed", key, d["dt"], acc_g)
        profile = pystrata.site.Profile(layers)
        # pyStrata's tolerance is in percent; PoroWave's (exported tol_relative) is relative. Both are run tight (revision
        # R1 audit): pyStrata at the same tolerance as PoroWave and at a ten times tighter one, to show that stopping does
        # not enter the comparison.
        tol_pct = 100.0 * float(r.get("tol_relative", 0.02))
        # independent layer objects per run (pyStrata layers are mutable and shared by profiles); results captured at once
        def solve(tp):
            prof_t = pystrata.site.Profile(copy.deepcopy(layers))
            calc_t = pystrata.propagation.EquivalentLinearCalculator(strain_ratio=d["Rgamma"], tolerance=tp, max_iterations=200)
            calc_t(motion, prof_t, prof_t.location("outcrop", index=-1))
            lay = prof_t[:-1]
            return (calc_t, prof_t, np.array([l.shear_mod_reduc for l in lay]), np.array([l.damping for l in lay]),
                    np.array([l.strain_max for l in lay]), float(max(prof_t.max_error)))
        calc, profile, GG, xi_n, gmax_n, err_n = solve(tol_pct)
        _, _, GG10, _, _, err_10 = solve(tol_pct / 10)
        xi = xi_n
        gmax = gmax_n
        out = pystrata.output.OutputCollection([pystrata.output.AccelerationTSOutput(pystrata.output.OutputLocation("outcrop", index=0))])
        out(calc)
        surf = np.asarray(out[0].values).ravel() * G_STD
        pw = np.array(r["surface_acc"])
        n = min(len(surf), len(pw), len(acc_g))
        pga_ps = np.max(np.abs(surf)); pga_pw = np.max(np.abs(pw))
        sa_ps = psa(surf[:n], d["dt"], periods); sa_pw = psa(pw[:n], d["dt"], periods)
        GGp = np.array(r["GG"]); xip = np.array(r["xi"]); gp = np.array(r["gamma_max"])
        res[key] = {
            "pystrata": {"GG": GG.tolist(), "xi": xi.tolist(), "gamma_max": gmax.tolist(), "pga_surface_g": pga_ps / G_STD,
                         "tolerance_percent": tol_pct, "max_rel_change_GG_at_tenfold_tighter_tol": float(np.max(np.abs(GG10 - GG) / GG)),
                         "final_max_error_percent": err_n, "final_max_error_percent_tight": err_10,
                         "iterations": getattr(calc, "iteration", getattr(calc, "iterations", None))},
            "porowave": {"GG": GGp.tolist(), "xi": xip.tolist(), "gamma_max": gp.tolist(), "pga_surface_g": pga_pw / G_STD,
                         "iterations": r["iterations"], "tolerance_relative": r.get("tol_relative"),
                         "last_change_GG": r.get("last_change_GG")},
            "max_abs_diff_GG": float(np.max(np.abs(GG - GGp))),
            "max_rel_diff_GG": float(np.max(np.abs(GG - GGp) / GGp)),
            "max_abs_diff_xi": float(np.max(np.abs(xi - xip))),
            "max_rel_diff_gamma_max": float(np.max(np.abs(gmax - gp) / gp)),
            "rel_diff_pga_surface": float(abs(pga_ps - pga_pw) / pga_pw),
            "max_rel_diff_psa_0p05_3s": float(np.max(np.abs(sa_ps - sa_pw) / sa_pw)),
            "surface_history_max_diff_over_peak": float(np.max(np.abs(surf[:n] - pw[:n])) / pga_pw),
            "periods": periods.tolist(), "psa_pystrata_g": (sa_ps / G_STD).tolist(), "psa_porowave_g": (sa_pw / G_STD).tolist(),
            "z_mid": d["z_mid"]}
        print(f"{key}: PGA surface pyStrata {pga_ps / G_STD:.4f} g, PoroWave {pga_pw / G_STD:.4f} g; "
              f"max |dG/Gmax| {res[key]['max_abs_diff_GG']:.4f}, max |dxi| {res[key]['max_abs_diff_xi']:.4f}, "
              f"max rel d gamma {res[key]['max_rel_diff_gamma_max']:.4f}, max rel d PSA {res[key]['max_rel_diff_psa_0p05_3s']:.4f}, "
              f"history {res[key]['surface_history_max_diff_over_peak']:.4f}")
    json.dump(res, open(dst, "w"), indent=1)


if __name__ == "__main__":
    main(sys.argv[1], sys.argv[2])
