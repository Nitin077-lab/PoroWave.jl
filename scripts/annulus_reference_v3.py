"""Stand-alone fast independent continuum observer.
50digit continuum coefficients; stable complex special functions checked
against an archived50digit evaluator. No FE values or fitted parameters.
"""
from pathlib import Path
import json,sys,hashlib
import mpmath as mp
import numpy as np
from scipy import special
snapshot=Path(__file__).resolve().parent.parent
sys.path.insert(0,str(snapshot/'reference'))
import axisymmetric_liner_reference as ar
material=json.loads((snapshot/'reference/UW_Q8_SAT_sealed_h025_native_manifest.json').read_text())['material']
liner={'E_Pa':2.6e10,'nu':.2,'density_kg_m3':2500.}
request=json.loads(Path(sys.argv[1]).read_text())
trusted=json.loads(Path(sys.argv[3]).read_text())
reference_hash=hashlib.sha256((snapshot/'reference/axisymmetric_liner_reference.py').read_bytes()).hexdigest()
assert trusted['digits']==50 and trusted['reference_sha256']==reference_hash and trusted['material']==material
sol=ar.solve(material,liner,digits=50);b=float(sol['outer_radius']);n=material['n'];G=material['G'];nu=material['nu'];ld=2*G*nu/(1-2*nu)
ks=[complex(k) for k,_ in sol['modes']]
# Form cancellation-sensitive ratios and moduli before converting to Float64.
rr=[complex(mp.mpf(str(n))*(ratio-1)) for _,ratio in sol['modes']]
bulk=[complex(mp.mpf(str(material['Q']))*(mp.mpf(str(material['alpha']))-mp.mpf(str(n))+mp.mpf(str(n))*ratio)) for _,ratio in sol['modes']]
normalJ=special.jv(0,ks[0]*b)
normalK=[special.kve(0,-1j*k*b) for k in ks]
def basis(radius,mode,kind):
    k=ks[mode]
    if kind=='J':z0=special.jv(0,k*radius)/normalJ;z1=special.jv(1,k*radius)/normalJ
    else:
        z=-1j*k*radius;expfactor=np.exp(1j*k*(radius-b))
        z0=special.kve(0,z)/normalK[mode]*expfactor
        z1=-1j*special.kve(1,z)/normalK[mode]*expfactor
    u=-k*z1;divu=-k*k*z0;du=divu-u/radius;p=bulk[mode]*k*k*z0
    relative=rr[mode]*u;w=u+relative/n
    sr=2*G*du+ld*divu-material['alpha']*p;st=2*G*u/radius+ld*divu-material['alpha']*p
    gradient=bulk[mode]*k*k*u
    return np.array([u,w,p,sr,st]),relative,gradient
scale=1e-5/basis(b,0,'J')[0][0];coefficients=[complex(v) for v in sol['coefficients'][:2]]
def evaluate(radius):
    inc,ir,ig=basis(radius,0,'J');incident=scale*inc;total=incident.copy();relative=scale*ir;gradient=scale*ig
    for j in (0,1):
        q,r,g=basis(radius,j,'H');total+=coefficients[j]*q;relative+=coefficients[j]*r;gradient+=coefficients[j]*g
    return total,incident,relative,gradient
c=lambda v:complex(v[0],v[1])
checks=[]
for row in trusted['rows']:
    radius=float(row['r']);q,inc,r,g=evaluate(radius)
    delta=np.abs(q-np.array([c(x) for x in row['total']]))
    assert max(delta[:2])<1e-13 and max(delta[2:])<1e-7
    assert abs(r-c(row['relative']))<1e-18 and abs(g-c(row['gradp']))<1e-7
    incdiff=np.abs(inc-np.array([c(x) for x in row['incident']]))
    assert max(incdiff[:2])<1e-13 and max(incdiff[2:])<1e-7
    ir=scale*basis(radius,0,'J')[1]
    old_inc_relative=n*(c(row['incident'][1])-c(row['incident'][0]))
    assert abs(ir-old_inc_relative)<1e-18
    checks.append({'r_m':radius,'state_absolute_differences':delta.tolist(),'relative_absolute_difference_m':abs(r-c(row['relative'])),'gradient_absolute_difference_Pa_per_m':abs(g-c(row['gradp']))})
print(f'Stable complex-special-function evaluator passed50digit reference checks at{len(checks)}radii.',flush=True)
pair=lambda z:[float(z.real),float(z.imag)]
rows=[]
for s in request['radii']:
    q,inc,r,g=evaluate(float(s));assert np.all(np.isfinite(q)) and np.isfinite(r) and np.isfinite(g)
    rows.append({'r':s,'total':[pair(v) for v in q],'incident':[pair(v) for v in inc],'relative':pair(r),'gradp':pair(g)})
liner_rows=[{'r':s,'state':[pair(complex(v)) for v in sol['lining'](mp.mpf(s))]} for s in request.get('liner_radii',[])]
output={'rows':rows,'liner_rows':liner_rows,'digits':50,'point_evaluation':'Float64 stable complex Bessel functions;50digit coefficients, point error independently checked; optional liner interface points evaluated with mpmath50digits',
 'audit':trusted['audit'],'material':material,'liner':liner,'reference_sha256':reference_hash,'equivalence_checks':checks,
 'trusted_reference_sha256':hashlib.sha256(Path(sys.argv[3]).read_bytes()).hexdigest(),
 'definition':'Independent continuum modes/interface solution. Field points use stable complex special functions with fixed absolute referee guards. This is not50digit evaluation at every point.'}
p=Path(sys.argv[2]);tmp=p.with_suffix(p.suffix+'.partial');tmp.write_text(json.dumps(output,indent=1));tmp.replace(p)
print(f'Completed {len(rows)} reference radii.',flush=True)
