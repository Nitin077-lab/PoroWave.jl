"""Near-surface soil properties of the update (final campaign): area-weighted mean and smallest G/Gmax of the elements
with centroid within DEPTH of the ground surface and |x| <= 12 m and <= R/2 = 1 m (above the crown), from
diag_GG_final, diag_centroids and diag_area of compare_practice.jl outputs.
Usage: NS_DEPTH=1.4 python3 near_surface.py files...   (default depth 1.4 m)
Same-volume comparison between meshes: the top 1.4 m is made of whole rows on L0 (0.7 m), L1 (0.467 m) and L2 (0.35 m)."""
import json, sys, os
depth = float(os.environ.get("NS_DEPTH", "1.4"))
for f in sys.argv[1:]:
    d = json.load(open(f)); k = [x for x in d if x.endswith("g") and isinstance(d[x], dict)][0]; x = d[k]["full"]
    G = x["diag_GG_final"]; C = x["diag_centroids"]; A = x["diag_area"]
    out = []
    for xmax in (12.0, 1.0):
        sel = [i for i in range(len(G)) if C[i][1] >= -depth and abs(C[i][0]) <= xmax]
        w = sum(A[i] for i in sel)
        out.append("|x|<=%g: n %d mean %.4f min %.4f" % (xmax, len(sel), sum(G[i] * A[i] for i in sel) / w, min(G[i] for i in sel)))
    print(os.path.basename(f), "| depth %.2f |" % depth, " ; ".join(out))
