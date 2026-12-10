"""Dump every result of compare_practice.jl in <dir> into one table (folders P2 and P2G4 of Sections 4.4 and 6.1).
One row per file and analysis (undrained / drained / full): peak N (kN/m), M (N m/m), dD (mm), p_wall (kPa), the
region summary of the update (M, GG_min_near, GG_crown) when present, converged flag, iterations and PML ratio.
Usage: python3 dump_results.py <dir> [<dir> ...] > results_dump.tsv
"""
import glob
import json
import os
import sys


def peak(x, q, scale=1.0):
    v = x.get(q)
    return v["peak"] * scale if isinstance(v, dict) and "peak" in v else float("nan")


print("\t".join(["file", "pga", "analysis", "N", "M", "dD", "p", "GG_min_near", "GG_crown", "converged",
                 "iterations", "pml_ratio"]))
for d in sys.argv[1:]:
    for f in sorted(glob.glob(os.path.join(d, "C_*.json"))):
        with open(f) as h:
            r = json.load(h)
        for pga in [k for k in r if k.endswith("g") and isinstance(r[k], dict)]:
            for lab, x in r[pga].items():
                if not isinstance(x, dict) or "M" not in x:
                    continue
                rs = x.get("region_summary", {}) or {}
                print("\t".join(str(v) for v in [
                    os.path.basename(f), pga, lab,
                    repr(peak(x, 'N', 1e-3)), repr(peak(x, 'M')), repr(peak(x, 'dD', 1e3)),
                    repr(peak(x, 'p_wall', 1e-3)),
                    repr(rs.get('GG_min_near', float('nan'))), repr(rs.get('GG_crown', float('nan'))),
                    x.get("converged", ""), x.get("iterations", ""), r.get("pml_ratio", "")]))
