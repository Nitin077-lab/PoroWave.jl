#!/usr/bin/env python3
"""Run the independent static cases of check (b): shapes from shapes_definitions.json (problem data only),
two limits x two loads x three meshes.  usage: python3 run_cases.py definitions.json outdir"""
import json, math, os, sys, pathlib
import numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import indep_static_fe as fe

defs = json.load(open(sys.argv[1])); out = pathlib.Path(sys.argv[2]); out.mkdir(parents=True, exist_ok=True)
G = defs['G']; nu = defs['nu']; El = defs['liner_E']; S0 = defs['S0']
loads = {'shear': [0.0, 0.0, S0], 'uniaxial': [0.0, -S0, 0.0]}
levels = [0.025, 0.025 / 1.5, 0.025 / 2.25] + ([0.025 / 3.375] if os.environ.get('INDEP_LEVELS', '3') == '4' else [])
only = os.environ.get('INDEP_ONLY')                  # optional comma-separated case filter, e.g. 'rr05_drained_shear'
for tag, sh in defs['shapes'].items():
    wall = fe.horseshoe(tuple(sh['center']), sh['r'], sh['depth'], sh['Ri'], sh['rc']) if sh['type'] == 'horseshoe' else \
        fe.rounded_rectangle(tuple(sh['center']), sh['a'], sh['b'], sh['rf'])
    st = sorted(set([float(x) for x in np.linspace(0, wall.L, 721)[:-1]] + [float(j) for j in wall.joins]))
    xs = [wall.at(s)[0] for s in np.linspace(0, wall.L, 4001)]
    cen = [(min(x for x, _ in xs) + max(x for x, _ in xs)) / 2, (min(y for _, y in xs) + max(y for _, y in xs)) / 2]
    for limit in ('drained', 'ideal_undrained'):
        for load in ('shear', 'uniaxial'):
            for lev, hw in enumerate(levels):
                name = f'{tag}_{limit}_{load}_h{lev}'
                if only and f'{tag}_{limit}_{load}' not in only.split(','): continue
                f = out / (name + '.json')
                if f.exists(): continue
                case = dict(shape=sh, tl=defs['tl'], R_out=defs['R_out'], center=cen,
                            mesh=dict(h_wall=hw, h_join=hw / 5, h_far=2.0),
                            soil=dict(G=G, nu=nu if limit == 'drained' else 0.5), liner=dict(E=El, nu=0.2),
                            stress=loads[load], stations=st, angles=list(np.linspace(0, math.pi, 37)[:-1]),
                            chord_center=sh['centroid'], save_solution=True)
                cf = out / (name + '.case.json'); json.dump(case, open(cf, 'w'))
                fe.main(str(cf), str(f))
                r = json.load(open(f))
                print(name, 'nodes', r['nodes'], 'dofs', r['dofs'], 'elapsed', round(r['elapsed_s'], 1), 'residual', r['residual'],
                      'Nmax', max(abs(q['N']) for q in r['rows']), flush=True)
