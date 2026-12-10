"""Stand-alone 256-bit source/reference checks, before any FE comparison."""
import os,socket,pathlib,json,time,hashlib
import mpmath as mp
from biot_line_force import material,modes,fields,symbol_checks,pde_check,green_radial
# (the original runs used a dedicated computer; no host requirement)
mp.mp.prec=256;start=time.time();out=pathlib.Path(os.environ['POROWAVE_RESULTS']);out.mkdir(parents=True,exist_ok=True)
def packed(v):
 if isinstance(v,dict):return {k:packed(x) for k,x in v.items()}
 if isinstance(v,(list,tuple)):return [packed(x) for x in v]
 if isinstance(v,mp.mpc):return [mp.nstr(v.real,75),mp.nstr(v.imag,75)]
 if isinstance(v,mp.mpf):return mp.nstr(v,75)
 return v
records=[];passed=True
for name,kd in [('diffusive','1e-5'),('transition','1')]:
 m=material(kd);wc=m['n']*m['g']/(m['kD']*m['tau']);om=2*mp.pi if name=='diffusive' else wc
 v=modes(m,om);symbol=symbol_checks(v);decay=1/v['k'][1].imag
 pde=pde_check(v,mp.mpf('.3')*decay,mp.mpf('.4')*decay)
 # Independent H representation at a moderate complex argument and scalar source
 # coefficient -2pi*r*g'(r)->1. At kr~1e-30 the O((kr)^2 log kr) remainder<1e-40.
 hank=abs(green_radial(v['k'][0],1)[0]-1j*mp.hankel1(0,v['k'][0])/4)/abs(green_radial(v['k'][0],1)[0])
 tiny=mp.mpf('1e-30')/abs(v['k'][0]);source=abs(-2*mp.pi*tiny*green_radial(v['k'][0],tiny)[1]-1)
 good=max(symbol,pde,hank,source)<mp.mpf('1e-40') and all(k.real>0 and k.imag>0 for k in [*v['k'],v['ks']])
 passed &= good
 samples=[]
 for rr in [decay/2,2*decay,mp.pi/v['ks'].real]:
  for angle in [mp.pi/7,mp.pi/3]:
   x,y=rr*mp.cos(angle),rr*mp.sin(angle);u,W,p,w=fields(v,x,y)
   samples.append(dict(x=x,y=y,U=u,W=W,p=p,w=w))
 rec=dict(case=name,material=m,omega=om,omega_over_omega_c=om/wc,kfast=v['k'][0],kslow=v['k'][1],kS=v['ks'],
  slow_imag_over_real=v['k'][1].imag/v['k'][1].real,symbol_error=symbol,pde_error=pde,hankel_K_error=hank,source_error=source,passed=good,samples=samples)
 records.append(rec);print(name,'PASS',good,'symbol',mp.nstr(symbol,6),'PDE',mp.nstr(pde,6),flush=True)
result=dict(passed=passed,bits=256,tolerance='1e-40',cases=records,elapsed_s=time.time()-start,
 source_sha256=hashlib.sha256(pathlib.Path(__file__).with_name('biot_line_force.py').read_bytes()).hexdigest(),
 scope='Independent relative-displacement Green reference for unit vertical mechanical line force, e^-iwt. Symbol inverse fixes force normalization; PDE checks away from source. No FE/PML accuracy claim; no fluid point force.')
(out/'biot_line_force_oracle.json').write_text(json.dumps(packed(result),indent=2)+'\n')
raise SystemExit(0 if passed else 1)
