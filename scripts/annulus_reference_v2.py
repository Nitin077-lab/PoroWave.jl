"""Stand-alone 50digit continuum evaluator with cached mode normalization.
Analytic differentiation is checked against the original arbitrary-precision
reference and mp.diff before any observations are accepted. No FE input/fits.
"""
from pathlib import Path
import sys,json,hashlib
import mpmath as mp
snapshot=Path(__file__).resolve().parent.parent
sys.path.insert(0,str(snapshot/'reference'))
import axisymmetric_liner_reference as ar
material=json.loads((snapshot/'reference/UW_Q8_SAT_sealed_h025_native_manifest.json').read_text())['material']
liner={'E_Pa':2.6e10,'nu':.2,'density_kg_m3':2500.}
request=json.loads(Path(sys.argv[1]).read_text());digits=int(request.get('digits',50))
fingerprint=hashlib.sha256((snapshot/'reference/axisymmetric_liner_reference.py').read_bytes()+Path(__file__).read_bytes()+json.dumps(material,sort_keys=True).encode()+str(digits).encode()).hexdigest()
cachepath=snapshot/'results/annulus_reference_cache_v2.json'
cached=json.loads(cachepath.read_text()) if cachepath.is_file() else {}
if cached.get('fingerprint')!=fingerprint:cached={}
sol=ar.solve(material,liner,digits=digits)
audit=cached['audit'] if cached else ar.audit(sol)
n=mp.mpf(str(material['n']));G=mp.mpf(str(material['G']));Q=mp.mpf(str(material['Q']));alpha=mp.mpf(str(material['alpha']))
nu=mp.mpf(str(material['nu']));ld=2*G*nu/(1-2*nu);b=sol['outer_radius']
def cyl(kind,order,z):
    return mp.besselj(order,z) if kind=='J' else 2/(mp.pi*1j)*mp.exp(-1j*mp.pi*order/2)*mp.besselk(order,-1j*z)
norms={(kind,j):cyl(kind,0,sol['modes'][j][0]*b) for kind,j in [('J',0),('H',0),('H',1)]}
def basis(radius,mode,kind):
    k,ratio=sol['modes'][mode];normal=norms[kind,mode]
    z0=cyl(kind,0,k*radius)/normal;z1=cyl(kind,1,k*radius)/normal
    u=-k*z1;divu=-k*k*z0;du=divu-u/radius;p=-Q*(alpha-n+n*ratio)*divu
    rr=2*G*du+ld*divu-alpha*p;tt=2*G*u/radius+ld*divu-alpha*p
    # d/dr p = Q*(alpha-n+n*ratio)*k^2*u, by dJ0/dr=-kJ1.
    gradp=Q*(alpha-n+n*ratio)*k*k*u
    return mp.matrix([u,ratio*u,p,rr,tt]),gradp
scale=mp.mpf('1e-5')/basis(b,0,'J')[0][0]
def evaluate(radius):
    j,g=basis(radius,0,'J');incident=scale*j;total=incident.copy();gradient=scale*g
    for mode in (0,1):
        v,d=basis(radius,mode,'H');total+=sol['coefficients'][mode]*v;gradient+=sol['coefficients'][mode]*d
    return total,incident,gradient
if cached:
    checks=cached['equivalence_checks']
else:
    checks=[]
    for r in (b,b+mp.mpf('.01'),b+mp.mpf('.1'),b+1,mp.mpf('8')):
        q,inc,gp=evaluate(r);original=sol['soil'](r);original_inc=sol['incident'](r);gd=mp.diff(lambda rr:sol['soil'](rr)[2],r)
        diff=max(abs(q[i]-original[i]) for i in range(5));incdiff=max(abs(inc[i]-original_inc[i]) for i in range(5));gdiff=abs(gp-gd)
        assert diff<mp.mpf('1e-25') and incdiff<mp.mpf('1e-25') and gdiff<mp.mpf('1e-25')
        checks.append({'r_m':float(r),'state_absolute_difference':float(diff),'incident_absolute_difference':float(incdiff),'gradient_absolute_difference':float(gdiff)})
print('50digit cached-normalization / analytic-gradient evaluator matches original reference and mp.diff at5radii.',flush=True)
def pair(z):return [float(mp.re(z)),float(mp.im(z))]
rows=[];pointcache=cached.get('points',{})
for index,s in enumerate(request['radii']):
    if s not in pointcache:
        radius=mp.mpf(s);q,inc,gp=evaluate(radius)
        pointcache[s]={'r':s,'total':[pair(x) for x in q],'incident':[pair(x) for x in inc],'relative':pair(n*(q[1]-q[0])),'gradp':pair(gp)}
    rows.append(pointcache[s])
    if (index+1)%100==0:print(f'Generated {index+1}/{len(request["radii"])} reference radii',flush=True)
out={'rows':rows,'digits':digits,'audit':audit,'material':material,'liner':liner,'equivalence_checks':checks,
 'reference_sha256':hashlib.sha256((snapshot/'reference/axisymmetric_liner_reference.py').read_bytes()).hexdigest(),
 'definition':'Same50digit continuum modes/interface coefficients. Cached fixed mode normalization; analytic pressure derivative independently checked against original mp.diff. Relative state computed before Float64 conversion.'}
cachetemp=cachepath.with_suffix('.json.partial');cachetemp.write_text(json.dumps({'fingerprint':fingerprint,'audit':audit,'equivalence_checks':checks,'points':pointcache}));cachetemp.replace(cachepath)
output=Path(sys.argv[2]);temporary=output.with_suffix(output.suffix+'.partial');temporary.write_text(json.dumps(out,indent=1));temporary.replace(output)
print(f'Completed {len(rows)} radii, {digits} digits',flush=True)
