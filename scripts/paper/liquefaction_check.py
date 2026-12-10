#!/usr/bin/env python3
"""Liquefaction triggering check of the sand of the comparison with standard practice (internal review, 13 Nov 2026).
Free field of the standard analysis (total-stress SHAKE-type column, <RAW>/Bb_column_<pga>g_profile.csv and
C_std_L0.json). Cyclic resistance: Andrus and Stokoe (2000), clean sand (Vs1* = 215 m/s), Mw = 7.5, scaled to Mw = 6.9
with MSF = 10^2.24 / Mw^2.56 (Youd et al. 2001). Cyclic stress: (i) simplified procedure 0.65 amax sigma_v/sigma'_v rd
with the computed surface PGA and rd = 1 - 0.00765 z; (ii) 0.65 tau_max / sigma'_v with tau_max = G_sec gamma_max of
the column row. Water table at the surface; sand of Table 2 (G_max = 60 MPa, n = 0.38, rho_s = 2650 kg/m3).
Run from the repository root (RAW as in closed_form_rows.py; default results/paper/eql_raw):
    python3 scripts/paper/liquefaction_check.py [RAW] > liquefaction_check_output.txt
"""
import csv, json, math, os, sys
RAW = sys.argv[1] if len(sys.argv) > 1 else os.path.join("results", "paper", "eql_raw")
Gmax, n, rs, rf, g = 60e6, 0.38, 2650.0, 1000.0, 9.81
rsat = (1 - n) * rs + n * rf
Vs = math.sqrt(Gmax / rsat)
std = json.load(open(os.path.join(RAW, "C_std_L0.json")))
MSF = 10**2.24 / 6.9**2.56
print(f"rho_sat {rsat:.0f} kg/m3, Vs {Vs:.0f} m/s, MSF(Mw 6.9) {MSF:.3f}")
for pga in ("0.1", "0.4"):
    amax = std[f"{pga}g"]["free_field"]["peak_surface_acc_g"]
    print(f"\nEl Centro scaled to {pga} g at the base outcrop; computed surface PGA {amax:.3f} g")
    print("z_m  sigma'v_kPa  Vs1_m/s  CRR_6.9  CSR_simplified  FS_simplified  gamma_max_%  CSR_column  FS_column")
    fsmin = [math.inf, math.inf]
    for r in csv.DictReader(open(os.path.join(RAW, f"Bb_column_{pga}g_profile.csv"))):
        z = float(r["z_mid"])
        if not 1.5 <= z <= 7.0:      # crown (2 m) to below the invert (6 m) of the tunnel, H = 4 m, R = 2 m
            continue
        sv, svp = rsat * g * z, (rsat - rf) * g * z
        Vs1 = Vs * (100e3 / svp) ** 0.25
        crr = math.inf if Vs1 >= 215 else (0.022 * (Vs1 / 100) ** 2 + 2.8 * (1 / (215 - Vs1) - 1 / 215)) * MSF
        csr = 0.65 * amax * sv / svp * (1 - 0.00765 * z)
        gam, GG = float(r["gamma_max_julia"]), float(r["GG_julia"])
        csrc = 0.65 * GG * Gmax * gam / svp
        fs1, fs2 = crr / csr, crr / csrc
        fsmin = [min(fsmin[0], fs1), min(fsmin[1], fs2)]
        print(f"{z:4.2f} {svp/1e3:8.1f} {Vs1:9.0f} {crr:9.3f} {csr:12.3f} {fs1:14.2f} {100*gam:12.4f} {csrc:11.3f} {fs2:10.2f}")
    print(f"minimum FS: simplified {fsmin[0]:.2f}, column stress {fsmin[1]:.2f}")
