"""Table 6 rows, ratios and text numbers of Section 6.1 from results_dump.tsv (level 0, 0.1 g, 64 x 16 m box: CMP_BOX=32:16)."""
import csv, sys
R = {}
for r in csv.DictReader(open(sys.argv[1] if len(sys.argv) > 1 else 'results_dump.tsv'), delimiter='\t'):
    R[(r['file'], r['analysis'])] = r
def g(f, a='full'):
    r = R[(f, a)]; return {k: float(r[k]) for k in ('N', 'M', 'dD', 'p', 'GG_min_near', 'GG_crown')}
std = 'C_std_L0_box_32_16_pga0p1.json'
U = g(std, 'undrained'); D = g(std, 'drained')
print("Std U", U); print("Std D", D)
cases = [('1e-5', '10^{-5}'), ('1e-3', '10^{-3}'), ('1e-2', '10^{-2}')]
nl = {}; fu = {}
for kd in ('1e-7', '1e-5', '1e-3', '1e-2'):
    for w in ('impermeable', 'free_draining'):
        nl[(kd, w)] = g(f'C_full_{kd}_{w}_L0_box_32_16_nolocal_pga0p1.json')
        fu[(kd, w)] = g(f'C_full_{kd}_{w}_L0_box_32_16_diagall_pga0p1.json')
fmt = lambda x, q: {'N': '%.2f', 'M': '%.0f', 'dD': '%.3f', 'p': '%.2f'}[q] % x
for lab, src in (('Full without update', nl), ('Full', fu)):
    for kd, tex in cases:
        a = src[(kd, 'impermeable')]; b = src[(kd, 'free_draining')]
        cells = [f"{fmt(a[q], q)} / {fmt(b[q], q)}" for q in ('N', 'M', 'dD')] + [f"{fmt(a['p'], 'p')} / 0"]
        print(f"{lab}, $k_D={tex}$ & imp. / f.-d. & " + " & ".join(cells) + r" \\")
ts = fu[('1e-7', 'impermeable')]
print("Total-stress 2D row:", " & ".join(fmt(ts[q], q) for q in ('N', 'M', 'dD', 'p')))
rng = lambda v: "%.2f--%.2f" % (min(v), max(v))
keys = [(kd, w) for kd, _ in cases for w in ('impermeable', 'free_draining')]
for q in ('N', 'M', 'dD'):
    print(q, "full/nl", rng([fu[k][q] / nl[k][q] for k in keys]), "| nl/U", rng([nl[k][q] / U[q] for k in keys]),
          "| full/U", rng([fu[k][q] / U[q] for k in keys]), "| full/D", rng([fu[k][q] / D[q] for k in keys]))
allk = [(kd, w) for kd in ('1e-7', '1e-5', '1e-3', '1e-2') for w in ('impermeable', 'free_draining')]
for q in ('N', 'M', 'dD', 'p'):
    v = [100 * (fu[k][q] / nl[k][q] - 1) for k in allk if nl[k][q] > 0]
    print("update effect", q, "%.1f .. %.1f %%" % (min(v), max(v)))
print("nl M vs U %:", {k: round(100 * (nl[k]['M'] / U['M'] - 1), 2) for k in allk})
print("p full imp:", [fu[(kd, 'impermeable')]['p'] for kd in ('1e-5', '1e-3', '1e-2')], "ratio to U:",
      [round(fu[(kd, 'impermeable')]['p'] / U['p'], 2) for kd in ('1e-5', '1e-3', '1e-2')])
for q in ('N', 'M', 'dD'):
    print("total-stress vs full 1e-5:", q, "imp %.2f%%" % (100 * (ts[q] / fu[('1e-5', 'impermeable')][q] - 1)),
          "fd %.2f%%" % (100 * (ts[q] / fu[('1e-5', 'free_draining')][q] - 1)))
print("drainage effect, full, imp 1e-5 -> 1e-2:", {q: "%.1f%%" % (100 * (fu[('1e-2', 'impermeable')][q] / fu[('1e-5', 'impermeable')][q] - 1)) for q in ('N', 'M', 'dD')})
print("drainage effect, full, fd 1e-5 -> 1e-2:", {q: "%.1f%%" % (100 * (fu[('1e-2', 'free_draining')][q] / fu[('1e-5', 'free_draining')][q] - 1)) for q in ('N', 'M', 'dD')})
print("liner imp vs fd max |diff| %%: %.2f" % max(abs(fu[(kd, 'free_draining')][q] / fu[(kd, 'impermeable')][q] - 1) * 100 for kd, _ in cases for q in ('N', 'M', 'dD')))
print("GG_min_near full:", {k: fu[k]['GG_min_near'] for k in allk})
print("update effect on p (imp):", ["%.1f" % (100 * (fu[(kd, 'impermeable')]['p'] / nl[(kd, 'impermeable')]['p'] - 1)) for kd in ('1e-7', '1e-5', '1e-3', '1e-2')])
print("supp decomposition table rows (no update | update):")
for kd in ('1e-7', '1e-5', '1e-3', '1e-2'):
    for w, wl in (('impermeable', 'imp.'), ('free_draining', 'f.-d.')):
        if kd == '1e-7' and w == 'free_draining':
            continue
        a = nl[(kd, w)]; b = fu[(kd, w)]
        pa = '0' if w == 'free_draining' else '%.2f' % a['p']; pb = '0' if w == 'free_draining' else '%.2f' % b['p']
        print(f"$10^{{{kd[2:]}}}$ & {wl} & %.2f & %.1f & %.3f & {pa} & %.2f & %.1f & %.3f & {pb} \\\\" % (a['N'], a['M'], a['dD'], b['N'], b['M'], b['dD']))
