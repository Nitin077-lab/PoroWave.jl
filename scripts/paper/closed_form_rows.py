#!/usr/bin/env python3
"""Closed-form liner forces of the relative stiffness method (Wang 1993), row "Closed form, undrained / drained" of
Table 6 (comparison with standard practice, Section 6.1). Free-field peak shear strain gamma_max and strain-compatible secant modulus at the depth
of the tunnel centre (z = H = 4 m), interpolated in the standard (SHAKE-type) column, <RAW>/Bb_column_<pga>g_profile.csv.
Liner of the paper: E_l = 100 E_d,max = 15.6 GPa, nu_l = 0.2, t = 0.1 m, R = 2 m (and a concrete liner,
E_l = 30 GPa, t = 0.3 m). Soil: drained nu = 0.3; undrained nu_u from K_u = K_d + alpha^2 M (Biot constants of Table 4).
Wang (1993): full slip M = K1 E_m R^2 gamma / (6 (1 + nu_m)), no-slip thrust T = K2 G_m R gamma (K1, K2 of Wang 1993);
the no-slip moment is taken equal to the full-slip moment, as in that method.
Run from the repository root (RAW = folder with Bb_column_<pga>g_profile.csv of scripts/eql/eql_column.jl;
default results/paper/eql_raw):
    python3 scripts/paper/closed_form_rows.py [RAW] > closed_form_rows_output.txt
"""
import csv, os, sys
RAW = sys.argv[1] if len(sys.argv) > 1 else os.path.join("results", "paper", "eql_raw")
Gmax, nu, n, Ks, Kf = 60e6, 0.3, 0.38, 36e9, 2.2e9
Kd0 = 2 * Gmax * (1 + nu) / (3 * (1 - 2 * nu)); alpha = 1 - Kd0 / Ks; M = 1 / (n / Kf + (alpha - n) / Ks)
R, H = 2.0, 4.0
def wang(Em, num, El, nul, t):
    I = t**3 / 12
    C = Em * (1 - nul**2) * R / (El * t * (1 + num) * (1 - 2 * num))
    F = Em * (1 - nul**2) * R**3 / (6 * El * I * (1 + num))
    K1 = 12 * (1 - num) / (2 * F + 5 - 6 * num)
    K2 = 1 + (F * ((1 - 2 * num) - (1 - 2 * num) * C) - 0.5 * (1 - 2 * num)**2 + 2) / \
             (F * ((3 - 2 * num) + (1 - 2 * num) * C) + C * (2.5 - 8 * num + 6 * num**2) + 6 - 8 * num)
    return F, C, K1, K2
for pga in ("0.1", "0.4"):
    rows = list(csv.DictReader(open(os.path.join(RAW, f"Bb_column_{pga}g_profile.csv"))))
    z = [float(r["z_mid"]) for r in rows]
    j = max(i for i in range(len(z)) if z[i] <= H)
    w = (H - z[j]) / (z[j + 1] - z[j])
    lerp = lambda key: (1 - w) * float(rows[j][key]) + w * float(rows[j + 1][key])
    gam, GG = lerp("gamma_max_julia"), lerp("GG_julia")
    G = GG * Gmax; Kd = Kd0 * GG; Ku = Kd + alpha**2 * M
    nuu = (3 * Ku - 2 * G) / (2 * (3 * Ku + G))
    print(f"\n{pga} g: gamma_max(z=4 m) = {100*gam:.4f} %, G/Gmax = {GG:.3f}, G = {G/1e6:.1f} MPa, nu_u = {nuu:.4f}")
    for liner, El, t in (("reference", 100 * 2 * Gmax * (1 + nu), 0.1), ("concrete", 30e9, 0.3)):
        for cond, num in (("drained", nu), ("undrained", nuu)):
            Em = 2 * G * (1 + num)
            F, C, K1, K2 = wang(Em, num, El, 0.2, t)
            Mfs = K1 * Em * R**2 * gam / (6 * (1 + num)); Tfs = Mfs / R; Tns = K2 * G * R * gam
            print(f"  {liner:9s} {cond:9s} F {F:7.2f} C {C:8.3f} | Wang: T no-slip {Tns/1e3:7.2f} kN/m, "
                  f"T full-slip {Tfs/1e3:6.2f} kN/m, M {Mfs:7.0f} N m/m")
