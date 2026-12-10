"""Stand-alone 256-bit reference checks for the additional PML-study cases.
Same algebra/PDE checks and 1e-40 threshold as check_biot_line_force.py, plus
the identity of the general material constructor and 64/96 versus 256 bit
field comparisons at sample points."""
import os, socket, pathlib, json, time, hashlib
import mpmath as mp
from biot_line_force import material, modes, fields, symbol_checks, pde_check
from pml_line_force_points import material_general, summary
# (the original runs used a dedicated computer; no host requirement)
out = pathlib.Path(os.environ['POROWAVE_RESULTS']); out.mkdir(parents=True, exist_ok=True)
start = time.time()
CASES = [
    ('D', dict(kd='1e-5'), lambda m: 2*mp.pi),
    ('T', dict(kd='1'), lambda m: m['n']*m['g']/(m['kD']*m['tau'])),
    ('P', dict(kd='1'), lambda m: 10*m['n']*m['g']/(m['kD']*m['tau'])),
    ('F', dict(kd='1e-5', G='1e9', nu='0.25'), lambda m: 20*mp.pi),
]
records = []; passed = True
mp.mp.prec = 256
a = material('1e-5'); b = material_general('1e-5')
ident = max(abs(a[k]-b[k]) for k in a)
passed &= ident == 0
for name, spec, omf in CASES:
    mp.mp.prec = 256
    m = material_general(**spec); om = omf(m); v = modes(m, om)
    sym = symbol_checks(v); decay = 1/v['k'][1].imag
    pde = pde_check(v, mp.mpf('.3')*decay, mp.mpf('.4')*decay)
    # second PDE point at a fraction of the shear wavelength (propagating zone)
    lam = 2*mp.pi/v['ks'].real
    pde2 = pde_check(v, mp.mpf('.21')*lam, mp.mpf('.13')*lam)
    good = max(sym, pde, pde2) < mp.mpf('1e-40') and all(k.real > 0 and k.imag > 0 for k in [*v['k'], v['ks']])
    pts = [(decay/2, decay/3), (lam/7, lam/5), (mp.mpf('40')*mp.cos(1), mp.mpf('40')*mp.sin(1)), (mp.mpf('0.1'), mp.mpf('0.05'))]
    ref = [fields(v, x, y) for x, y in pts]
    precision_diff = {}
    for bits in (64, 96):
        mp.mp.prec = bits
        mb = material_general(**spec); vb = modes(mb, omf(mb)); worst = mp.mpf(0)
        for (x, y), r in zip(pts, ref):
            f = fields(vb, mp.mpf(x), mp.mpf(y))
            for qa, qb in ((f[0], r[0]), (f[1], r[1]), (f[3], r[3])):
                worst = max(worst, mp.sqrt(sum(abs(qa[i]-qb[i])**2 for i in (0, 1)))/mp.sqrt(sum(abs(qb[i])**2 for i in (0, 1))))
            worst = max(worst, abs(f[2]-r[2])/abs(r[2]))
        precision_diff[str(bits)] = float(worst)
    mp.mp.prec = 256
    good &= precision_diff['96'] <= 1e-15
    passed &= good
    rec = dict(case=name, material={k: str(x) for k, x in spec.items()}, summary=summary(m, om),
               symbol_error=float(sym), pde_error_slow_scale=float(pde), pde_error_shear_scale=float(pde2),
               precision_difference_vs_256=precision_diff, passed=bool(good))
    records.append(rec)
    print(name, 'PASS', good, 'symbol', mp.nstr(sym, 4), 'PDE', mp.nstr(pde, 4), mp.nstr(pde2, 4), precision_diff, flush=True)
res = dict(passed=bool(passed), constructor_identity_max_abs_difference=float(ident), bits=256, tolerance='1e-40',
           cases=records, elapsed_s=time.time()-start,
           source_sha256={n: hashlib.sha256(pathlib.Path(__file__).with_name(n).read_bytes()).hexdigest()
                          for n in ('biot_line_force.py', 'pml_line_force_points.py', 'check_pml_cases.py')})
(out/'pml_cases_oracle.json').write_text(json.dumps(res, indent=1)+'\n')
raise SystemExit(0 if passed else 1)
