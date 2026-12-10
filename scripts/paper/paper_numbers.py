"""Numbers of the paper from the stored result files (sections T1-T8; scripts/paper/REPRODUCE.md names the section
used for each table). Run from the repository root:
    python3 scripts/paper/paper_numbers.py [--box32 DIR] [--rev1 DIR] [--rev1b DIR] [--rev1c DIR] [--only T4,T7] > paper_numbers_output.txt
The option names are the folder names of the data archive. Without --only, all sections are printed and every folder
must be complete. --only prints the named sections and reads only their files: T4 (horseshoe profiles) reads
<rev1>/shapes/dynamic (--horseshoe-only is the same as --only T4); T7 (timing) reads <rev1>/A_b_timedomain.json,
<rev1b>/bench_phases.json, <box32>/C_full_1e-5_impermeable_L0_box_16_16_pga0p1.json and
<rev1c>/results_T/C_full_1e-5_impermeable_L0_box_16_16_pga0p1.json.
  --box32  : 32 x 16 m runs (default results/paper/box32x16_runs)
  --rev1   : shapes/dynamic, A_b_timedomain.json, pystrata_compare.json, opensees_hs.json and further 32 x 16 m runs
             (default results/paper/rev1/results)
  --rev1b  : interface-spring runs and bench_phases.json (default results/paper/rev1b/results)
  --rev1c  : folder with results_T/ and gates/ (default results/paper/rev1c)
"""
import argparse
import glob
import json
import os

_ap = argparse.ArgumentParser(description="Numbers of the paper from stored result files.")
_ap.add_argument("--box32", default=os.path.join("results", "paper", "box32x16_runs"))
_ap.add_argument("--rev1", default=os.path.join("results", "paper", "rev1", "results"))
_ap.add_argument("--rev1b", default=os.path.join("results", "paper", "rev1b", "results"))
_ap.add_argument("--rev1c", default=os.path.join("results", "paper", "rev1c"))
_ap.add_argument("--only", default="", help="comma-separated sections to print, e.g. T4 or T7 (default: all)")
_ap.add_argument("--horseshoe-only", action="store_true", help="same as --only T4: horseshoe profiles from <rev1>/shapes/dynamic")
_args = _ap.parse_args()
ONLY = {t.strip().upper() for t in _args.only.split(",") if t.strip()} | ({"T4"} if _args.horseshoe_only else set())


def want(section):
    return not ONLY or section in ONLY


REV3 = _args.box32
R1 = _args.rev1
R1B = _args.rev1b
R1C = _args.rev1c


def load(path):
    return json.load(open(path))


def run(folder, name):
    d = load(os.path.join(folder, name))
    return d["0.1g"]


def full(folder, name):
    return run(folder, name)["full"]


def pk(x, q):
    return x[q]["peak"]


def line(label, x, extra=""):
    print(f"  {label:44s} N {pk(x,'N')/1e3:7.2f} kN/m  M {pk(x,'M'):7.1f} N m/m  dD {1e3*pk(x,'dD'):6.3f} mm  "
          f"p_wall {pk(x,'p_wall')/1e3:6.2f} kPa {extra}")


# ------------------------------------------------------------------ T1 decomposition
if want("T1") or want("T2") or want("T5"):         # standard analysis of the 32 x 16 m box: reference of T1, T2, T5
    std = run(REV3, "C_std_L0_box_16_16_pga0p1.json")
    stdU, stdD = std["undrained"], std["drained"]
if want("T1"):
    print("== T1 decomposition (32 x 16 m box, 0.1 g, level 0)")
    line("standard undrained", stdU); line("standard drained", stdD)
    for kd, wall in (("1e-7", "impermeable"), ("1e-5", "impermeable"), ("1e-5", "free_draining"), ("1e-3", "impermeable"),
                     ("1e-3", "free_draining"), ("1e-2", "impermeable"), ("1e-2", "free_draining")):
        fn = f"C_full_{kd}_{wall}_L0_box_16_16_pga0p1.json"
        nl = f"C_full_{kd}_{wall}_L0_box_16_16_nolocal_pga0p1.json"
        f = full(REV3, fn) if os.path.exists(os.path.join(REV3, fn)) else None
        n = full(R1, nl) if os.path.exists(os.path.join(R1, nl)) else None
        if n is not None:
            line(f"no update  kD {kd} {wall}", n, f"M/stdU {pk(n,'M')/pk(stdU,'M'):.3f} M/stdD {pk(n,'M')/pk(stdD,'M'):.3f}")
        if f is not None:
            line(f"full       kD {kd} {wall}", f, f"M/stdU {pk(f,'M')/pk(stdU,'M'):.3f} M/stdD {pk(f,'M')/pk(stdD,'M'):.3f} "
                 f"GG(r<=2R) {f['GG_r_le_2R'][0]:.3f}-{f['GG_r_le_2R'][1]:.3f}")
        if f is not None and n is not None:
            print(f"    update effect: M {100*(pk(f,'M')/pk(n,'M')-1):+.1f} %, N {100*(pk(f,'N')/pk(n,'N')-1):+.1f} %, "
                  f"dD {100*(pk(f,'dD')/pk(n,'dD')-1):+.1f} %, p_wall {100*(pk(f,'p_wall')/max(pk(n,'p_wall'),1e-30)-1) if pk(n,'p_wall')>0 else 0:+.1f} %")

# ------------------------------------------------------------------ T2 region and mesh
yc, R = -4.0, 2.0


def crown_mean(f):
    c = f.get("diag_centroids"); g = f.get("diag_GG_final")
    if not c:
        return float("nan")
    sel = [g[i] for i, (x, y) in enumerate(c) if abs(x) <= R / 2 and yc + R <= y <= yc + 1.5 * R]
    return sum(sel) / len(sel)


if want("T2"):
    print("\n== T2 updated region (kD 1e-5, impermeable liner)")
    rows = [("box 32x16, zone 2/2", R1, "C_full_1e-5_impermeable_L0_box_16_16_diag_pga0p1.json", "C_std_L0_box_16_16_pga0p1.json", REV3),
            ("box 48x16, zone 2/2", R1, "C_full_1e-5_impermeable_L0_box_24_16_diag_pga0p1.json", "C_std_L0_box_24_16_pga0p1.json", R1),
            ("box 48x18, zone 2/2", R1, "C_full_1e-5_impermeable_L0_box_24_18_diag_pga0p1.json", "C_std_L0_box_24_18_pga0p1.json", R1),
            ("box 32x16, zone 1/1", R1, "C_full_1e-5_impermeable_L0_ramp_1_1_box_16_16_diag_pga0p1.json", "C_std_L0_box_16_16_pga0p1.json", REV3),
            ("box 32x16, zone 3/3", R1, "C_full_1e-5_impermeable_L0_ramp_3_3_box_16_16_diag_pga0p1.json", "C_std_L0_box_16_16_pga0p1.json", REV3)]
    for lab, fold, fn, sn, sfold in rows:
        f = full(fold, fn); s = run(sfold, sn)["undrained"]
        line(lab, f, f"stdU M {pk(s,'M'):.1f} ratio {pk(f,'M')/pk(s,'M'):.3f} GGmin {f['GG_r_le_2R'][0]:.3f} crown {crown_mean(f):.3f} it {f['iterations']}")
    print("  mesh level 1 (32 x 16 m box):")
    s1 = run(R1, "C_std_L1_box_16_16_pga0p1.json")
    line("standard undrained L1", s1["undrained"], f"vs L0 {100*(pk(s1['undrained'],'M')/pk(stdU,'M')-1):+.1f} %")
    line("standard drained L1", s1["drained"], f"vs L0 {100*(pk(s1['drained'],'M')/pk(stdD,'M')-1):+.1f} %")
    f1 = full(R1, "C_full_1e-5_impermeable_L1_box_16_16_diag_pga0p1.json")
    line("full L1 plain iteration", f1, f"converged {f1['converged']} it {f1['iterations']} dofs {f1['dofs']}")
    for fn in sorted(glob.glob(os.path.join(R1C, "results", "C_full_*L*_relax*json")) + glob.glob(os.path.join(R1C, "results", "C_full_*avg_patch*json"))):
        f = load(fn)["0.1g"]["full"]
        line(os.path.basename(fn)[7:60], f, f"converged {f['converged']} it {f['iterations']}")

# ------------------------------------------------------------------ T3 soil assumptions
if want("T3"):
    print("\n== T3 soil assumptions (kD 1e-5, impermeable)")
    for lab, fn, sn, sfold in (("reference", "C_full_1e-5_impermeable_L0_box_16_16_diag_pga0p1.json", "C_std_L0_box_16_16_pga0p1.json", REV3),
                               ("gamma_xy", "C_full_1e-5_impermeable_L0_box_16_16_diag_gxy_pga0p1.json", "C_std_L0_box_16_16_pga0p1.json", REV3),
                               ("octahedral", "C_full_1e-5_impermeable_L0_box_16_16_diag_goct_pga0p1.json", "C_std_L0_box_16_16_pga0p1.json", REV3),
                               ("R_gamma 0.5", "C_full_1e-5_impermeable_L0_box_16_16_diag_rg0p5_pga0p1.json", "C_std_L0_box_16_16_rg0p5_pga0p1.json", R1),
                               ("R_gamma 0.7", "C_full_1e-5_impermeable_L0_box_16_16_diag_rg0p7_pga0p1.json", "C_std_L0_box_16_16_rg0p7_pga0p1.json", R1),
                               ("Gmax ~ sigma^0.5 above axis", "C_full_1e-5_impermeable_L0_box_16_16_diag_gmax0p5_pga0p1.json", "C_std_L0_box_16_16_gmax0p5_pga0p1.json", R1)):
        f = full(R1, fn); s = run(sfold, sn)
        line(lab, f, f"stdU M {pk(s['undrained'],'M'):.1f} stdD M {pk(s['drained'],'M'):.1f} ratio U {pk(f,'M')/pk(s['undrained'],'M'):.3f} "
             f"ratio D {pk(f,'M')/pk(s['drained'],'M'):.3f} GGmin {f['GG_r_le_2R'][0]:.3f} (G {60*f['GG_r_le_2R'][0]:.1f} MPa) crown {crown_mean(f):.3f}")
    for lab, fn in (("kD 1e-2 f.-d. octahedral", "C_full_1e-2_free_draining_L0_box_16_16_goct_pga0p1.json"),
                    ("kD 1e-2 f.-d. Gmax profile", "C_full_1e-2_free_draining_L0_box_16_16_gmax0p5_pga0p1.json")):
        line(lab, full(R1, fn), f"GGmin {full(R1, fn)['GG_r_le_2R'][0]:.3f}")
    print(f"  Rgamma reference = {load(os.path.join(REV3, 'C_std_L0_box_16_16_pga0p1.json'))['Rgamma']:.3f}")

# ------------------------------------------------------------------ T4 horseshoe profiles
if want("T4"):
    print("\n== T4 horseshoe profiles: peak |M| (recovered, Mr) and ratio to the equal-area circle, per level")
    SH = os.path.join(R1, "shapes", "dynamic")
    lv = ("0.8", "1.0", "1.25", "1.6")
    ci = {l: max(abs(complex(*z)) if isinstance(z, list) else abs(z) for z in load(os.path.join(SH, f"ci_sv_{l}.json"))["Mr"]) for l in lv}
    for c in ("hs_sv", "hs_sv_rc0125", "hs_sv_rc050", "hs_sv_ri2_rc050", "hs_sv_rw3"):
        vals = []
        for l in lv:
            d = load(os.path.join(SH, f"{c}_{l}.json"))
            m = max(abs(complex(*z)) if isinstance(z, list) else abs(z) for z in d["Mr"])
            n = max(abs(complex(*z)) if isinstance(z, list) else abs(z) for z in d["Nr"])
            vals.append((m, n, m / ci[l]))
        print(f"  {c:18s} M " + " ".join(f"{v[0]:8.1f}" for v in vals) + " | ratio " + " ".join(f"{v[2]:.3f}" for v in vals)
              + f" | N {vals[-1][1]/1e3:.1f} kN/m | perimeter {d['perimeter']:.3f} m")
    print("  circle M " + " ".join(f"{ci[l]:8.1f}" for l in lv))

# ------------------------------------------------------------------ T5 interface stiffness
if want("T5"):
    print("\n== T5 interface of finite stiffness (k_n rigid, k_s in G/R = 3e7 Pa/m units)")
    for ks, lab in (("3e6", "0.1"), ("3e7", "1"), ("3e8", "10"), ("3e9", "100")):
        s = run(R1B, f"C_std_L0_box_16_16_pga0p1_spring_Inf_{ks}.json"); f = full(R1B, f"C_full_1e-5_impermeable_L0_box_16_16_pga0p1_spring_Inf_{ks}.json")
        line(f"k_s = {lab} G/R full", f, f"stdU M {pk(s['undrained'],'M'):.1f} N {pk(s['undrained'],'N')/1e3:.2f} stdD M {pk(s['drained'],'M'):.1f} "
             f"ratio U {pk(f,'M')/pk(s['undrained'],'M'):.3f}")
    sl = run(REV3, "C_std_L0_box_16_16_pga0p1_slip.json"); fs = full(REV3, "C_full_1e-5_impermeable_L0_box_16_16_pga0p1_slip.json")
    line("full slip full", fs, f"stdU M {pk(sl['undrained'],'M'):.1f} ratio {pk(fs,'M')/pk(sl['undrained'],'M'):.3f}")
    fb = full(REV3, "C_full_1e-5_impermeable_L0_box_16_16_pga0p1.json")
    line("no slip full", fb, f"ratio {pk(fb,'M')/pk(stdU,'M'):.3f}")

# ------------------------------------------------------------------ T6 regression of the release code
if want("T6"):
    print("\n== T6 release code: 32 x 16 m earthquake cases (compare with T1)")
    r = run(R1B, "C_std_L0_box_16_16_pga0p1.json"); line("std U (release)", r["undrained"]); line("std D (release)", r["drained"])
    line("full 1e-5 imp (release)", full(R1B, "C_full_1e-5_impermeable_L0_box_16_16_pga0p1.json"))
    line("no update 1e-5 imp (release)", full(R1B, "C_full_1e-5_impermeable_L0_box_16_16_nolocal_pga0p1.json"))

# ------------------------------------------------------------------ T7 timing
if want("T7"):
    print("\n== T7 timing")
    a = load(os.path.join(R1, "A_b_timedomain.json"))
    print(f"  same mesh: {a['elements']} elements, {a['dofs']} reduced dofs; frequency superposition {a['fs_bins']} frequencies {a['fs_seconds']:.0f} s "
          f"({a['fs_seconds']/a['fs_bins']:.1f} s each); peak RSS {a['peak_rss_gib']:.2f} GiB")
    for k in sorted(a["td_vs_fs"], key=float, reverse=True):
        e = a["td_vs_fs"][k]
        print(f"  HHT dt {float(k):.5f} s, {e['steps']} steps: {e['hht_seconds']:.0f} s, max error N {e['errors']['N']:.1e} M {e['errors']['M']:.1e} p {e['errors']['p']:.1e}")
    b = load(os.path.join(R1B, "bench_phases.json"))
    print(f"  32 m model: {b['elements']} elements, {b['dofs']} reduced dofs")
    for row in b["rows"]:
        print(f"    f {row['f_Hz']} Hz: assembly {row['assemble_s']:.2f} reduction {row['reduce_s']:.2f} analysis {row['analysis_s']:.2f} "
              f"factorization {row['factor_s']:.2f} solve {row['solve_s']:.2f} | fd_solve {row['fd_solve_total_s']:.2f} s")
    for row in b.get("planned", []):
        print(f"    planned assembly f {row['f_Hz']} Hz: fd_solve {row['fd_solve_total_s']:.2f} s")
    f0 = full(REV3, "C_full_1e-5_impermeable_L0_box_16_16_pga0p1.json"); fT = full(os.path.join(R1C, "results_T"), "C_full_1e-5_impermeable_L0_box_16_16_pga0p1.json")
    print(f"  full EQL run (5 iterations, 8 workers): default {f0['seconds']:.0f} s; reuse + planned assembly {fT['seconds']:.0f} s; "
          f"M {pk(f0,'M'):.4f} vs {pk(fT,'M'):.4f} (rel {abs(pk(fT,'M')/pk(f0,'M')-1):.1e})")
    g = load(os.path.join(R1C, "gates", "g94_solve_cache.json")) if os.path.exists(os.path.join(R1C, "gates", "g94_solve_cache.json")) else None
    if g:
        print(f"  G94: max rel diff {g['max_rel_diff']:.1e}, default {g['default_s']:.1f} s, reuse {g['reuse_s']:.1f} s")

# ------------------------------------------------------------------ T8 external programs
if want("T8"):
    print("\n== T8 external programs")
    p = load(os.path.join(R1, "pystrata_compare.json"))
    print(f"  pyStrata {p['pystrata_version']}, {p['layers']} layers")
    for k in ("0.1g", "0.4g"):
        q = p[k]
        print(f"    {k}: PGA pyStrata {q['pystrata']['pga_surface_g']:.4f} g PoroWave {q['porowave']['pga_surface_g']:.4f} g (rel {q['rel_diff_pga_surface']:.4f}); "
              f"max |dGG| {q['max_abs_diff_GG']:.4f} (rel {q['max_rel_diff_GG']:.4f}); max |dxi| {q['max_abs_diff_xi']:.4f}; "
              f"max rel d gamma {q['max_rel_diff_gamma_max']:.4f}; max rel d PSA {q['max_rel_diff_psa_0p05_3s']:.4f}; history {q['surface_history_max_diff_over_peak']:.4f}; "
              f"iterations PW {q['porowave']['iterations']}; max gamma PW {max(q['porowave']['gamma_max']):.2e}")
    o = load(os.path.join(R1, "opensees_hs.json"))
    print(f"  OpenSees {o['opensees_version']} ({o['element']}); unit horseshoe area {o['geometry']['unit_area']:.8f}")
    for lev, v in o["levels"].items():
        for load_ in ("shear", "uniaxial"):
            q = v[load_]
            print(f"    level {lev} {load_}: dofs {q['dofs']}, N diff/peak {q['N_diff_over_peak_vs_PoroWave']:.5f}, M diff/peak {q['M_diff_over_peak_vs_PoroWave']:.5f}, "
                  f"|N| {q['N_peak_OS']:.0f}/{q['N_peak_PW']:.0f}, |M| {q['M_peak_OS']:.1f}/{q['M_peak_PW']:.1f}")
