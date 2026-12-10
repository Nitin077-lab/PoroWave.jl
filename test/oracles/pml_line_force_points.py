"""Exact full-space Biot line-force fields at requested points, for the PML study.
Uses only biot_line_force.py (mpmath, no FE-solver imports). A general material
constructor mirrors biot_line_force.material and reproduces it exactly for the
production parameters (asserted in the 'modes' mode). Usage:
  python3 pml_line_force_points.py modes  out.json cases.json  # regime table
  python3 pml_line_force_points.py points in.json out.json     # fields at points
in.json: {"prec":bits,"cases":[{"name":..,"material":{..},"omega":..,"points":[[x,y],..]}]}
Output per point: U, W, w (2-vectors) and p as [re,im]; unit vertical force (j=1).
"""
import sys, json, time
import mpmath as mp
from biot_line_force import material, modes, fields


def material_general(kd, tau='1', G='1e7', nu='.3', n='.35', rhos='2650', rhof='1000',
                     Ks='36e9', Kf='2.2e9', g='9.8'):
    G = mp.mpf(G); nu = mp.mpf(nu); n = mp.mpf(n); Ks = mp.mpf(Ks); Kf = mp.mpf(Kf)
    Kd = 2*G*(1+nu)/(3*(1-2*nu)); alpha = 1-Kd/Ks
    M = 1/(n/Kf+(alpha-n)/Ks)
    return dict(G=G, nu=nu, n=n, rhos=mp.mpf(rhos), rhof=mp.mpf(rhof), alpha=alpha, M=M,
                kD=mp.mpf(kd), g=mp.mpf(g), tau=mp.mpf(tau))


def mat_from(spec):
    return material_general(**{k: str(v) for k, v in spec.items()})


def c2(z):
    return [float(mp.re(z)), float(mp.im(z))]


def omega_of(c, m):
    if 'omega' in c:
        return mp.mpf(repr(c['omega']))
    return mp.mpf(repr(c['omega_over_omega_c']))*m['n']*m['g']/(m['kD']*m['tau'])


def summary(m, omega):
    v = modes(m, omega); wc = m['n']*m['g']/(m['kD']*m['tau'])
    out = dict(omega=float(omega), omega_over_omega_c=float(omega/wc), omega_c=float(wc))
    for name, k in (('fast', v['k'][0]), ('slow', v['k'][1]), ('S', v['ks'])):
        out[name] = dict(k=c2(k), wavelength=float(2*mp.pi/mp.re(k)), decay_length=float(1/mp.im(k)),
                         imag_over_real=float(mp.im(k)/mp.re(k)),
                         nepers_per_wavelength=float(2*mp.pi*mp.im(k)/mp.re(k)))
    return out


if __name__ == '__main__':
    mode = sys.argv[1]
    if mode == 'modes':
        mp.mp.prec = 128
        a = material('1e-5'); b = material_general('1e-5')
        ident = max(abs(a[k]-b[k])/abs(a[k]) for k in a)
        assert ident == 0, ident
        cases = json.load(open(sys.argv[3]))
        res = dict(constructor_identity=float(ident), cases=[])
        for c in cases:
            m = mat_from(c['material']); s = summary(m, omega_of(c, m))
            s['name'] = c['name']; s['material'] = c['material']; res['cases'].append(s)
        open(sys.argv[2], 'w').write(json.dumps(res, indent=1))
    elif mode == 'points':
        req = json.load(open(sys.argv[2])); mp.mp.prec = int(req.get('prec', 96)); t0 = time.time(); out = []
        for c in req['cases']:
            m = mat_from(c['material']); om = omega_of(c, m); v = modes(m, om)
            vals = []
            for x, y in c['points']:
                u, W, p, w = fields(v, mp.mpf(repr(x)), mp.mpf(repr(y)))
                vals.append(dict(U=[c2(z) for z in u], W=[c2(z) for z in W], w=[c2(z) for z in w], p=c2(p)))
            out.append(dict(name=c['name'], summary=summary(m, om), values=vals))
        json.dump(dict(prec=mp.mp.prec, elapsed_s=time.time()-t0, cases=out), open(sys.argv[3], 'w'))
