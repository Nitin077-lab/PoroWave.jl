"""Independent harmonic full-space poroelastic tunnel/elastic-liner reference.
Nitin Tiwari and Antonio Bobet. Axisymmetric fast-P incident mode, not Rayleigh.
Run with .reference_env/bin/python (mpmath==1.3.0, project-local environment).
No Abaqus matrices, nodal values or fitted coefficients enter this reference.
"""
from pathlib import Path
import json
import mpmath as mp

ROOT = Path(__file__).resolve().parent


def solve(material, liner, radius=2., thickness=.1, frequency=1., amplitude=1e-5, digits=60):
    mp.mp.dps = digits
    p = {name:mp.mpf(str(value)) for name,value in material.items()}
    ell = {name:mp.mpf(str(liner[name])) for name in ['E_Pa','nu','density_kg_m3']}
    b, a = mp.mpf(str(radius)), mp.mpf(str(radius-thickness))
    omega = 2*mp.pi*mp.mpf(str(frequency))
    n, G, Q, alpha = [p[k] for k in ['n','G','Q','alpha']]
    lam = 2*G*p['nu']/(1-2*p['nu'])
    ms, mf = (1-n)*p['rho_s'], n*p['rho_f']
    drag = n*n*p['rho_f']*p['g']/p['k_Darcy']
    stiffness = mp.matrix([[lam+2*G+(alpha-n)**2*Q,n*(alpha-n)*Q],
                           [n*(alpha-n)*Q,n*n*Q]])
    dynamic = omega**2*mp.diag([ms,mf])+1j*omega*drag*mp.matrix([[1,-1],[-1,1]])
    values, vectors = mp.eig(stiffness**-1*dynamic)
    order = sorted(range(2), key=lambda j:abs(values[j]))
    modes = [(mp.sqrt(values[j]), vectors[1,j]/vectors[0,j]) for j in order]
    assert all(k.real>0 and k.imag>0 for k,_ in modes)
    gl = ell['E_Pa']/(2*(1+ell['nu']))
    ll = 2*gl*ell['nu']/(1-2*ell['nu'])
    kl = omega*mp.sqrt(ell['density_kg_m3']/(ll+2*gl))

    def cylinder(kind, order, z):
        if kind == 'H':
            # DLMF10.27.8: evaluate the decaying outgoing mode through K,
            # avoiding cancellation between exponentially growing J and Y
            # at the strongly attenuated slow-mode arguments.
            return 2/(mp.pi*1j)*mp.exp(-1j*mp.pi*order/2)*mp.besselk(order,-1j*z)
        return {'J':mp.besselj,'Y':mp.bessely}[kind](order,z)

    def basis(r, k, ratio, kind, shear, lame, aq, porosity):
        # Normalize potential at the outer liner radius to avoid extremely
        # small unscaled outgoing slow-mode columns at physical conductivity.
        normalization = cylinder(kind,0,k*b)
        z0 = cylinder(kind,0,k*r)/normalization
        z1 = cylinder(kind,1,k*r)/normalization
        u = -k*z1
        divergence = -k*k*z0
        du = divergence-u/r
        pore = -aq*(alpha-porosity+porosity*ratio)*divergence
        rr = 2*shear*du+lame*divergence-alpha*pore
        tt = 2*shear*u/r+lame*divergence-alpha*pore
        return mp.matrix([u,ratio*u,pore,rr,tt])

    def soil_mode(r, mode, kind):
        k, ratio = modes[mode]
        return basis(r,k,ratio,kind,G,lam,Q,n)

    def liner_mode(r, kind):
        return basis(r,kl,0,kind,gl,ll,0,0)

    incident_scale = mp.mpf(str(amplitude))/soil_mode(b,0,'J')[0]
    incident = lambda r:incident_scale*soil_mode(r,0,'J')
    s = [soil_mode(b,j,'H') for j in range(2)]
    l = [liner_mode(b,kind) for kind in ['J','Y']]
    li = [liner_mode(a,kind) for kind in ['J','Y']]
    matrix = mp.matrix([[s[0][0],s[1][0],-l[0][0],-l[1][0]],
                        [s[0][3],s[1][3],-l[0][3],-l[1][3]],
                        [s[0][1]-s[0][0],s[1][1]-s[1][0],0,0],
                        [0,0,li[0][3],li[1][3]]])
    inc = incident(b)
    rhs = mp.matrix([-inc[0],-inc[3],-(inc[1]-inc[0]),0])
    coefficients = mp.lu_solve(matrix,rhs)
    soil = lambda r:incident(r)+sum((coefficients[j]*soil_mode(r,j,'H') for j in range(2)),mp.matrix(5,1))
    lining = lambda r:sum((coefficients[j+2]*liner_mode(r,kind) for j,kind in enumerate(['J','Y'])),mp.matrix(5,1))
    return dict(material=p,liner=ell,inner_radius=a,outer_radius=b,omega=omega,
                modes=modes,soil=soil,lining=lining,incident=incident,
                coefficients=coefficients,digits=digits,masses=(ms,mf),drag=drag)


def audit(sol):
    mp.mp.dps = sol['digits']
    b, a, omega = sol['outer_radius'],sol['inner_radius'],sol['omega']
    soil, liner = sol['soil'],sol['lining']
    s, l = soil(b),liner(b)
    displacement_scale = max(abs(s[0]),mp.mpf('1e-30'))
    stress_scale = max(abs(s[3]),abs(s[4]),abs(l[3]),abs(l[4]),mp.mpf('1e-30'))
    boundary = dict(solid_displacement=abs(s[0]-l[0])/displacement_scale,
                    total_radial_traction=abs(s[3]-l[3])/stress_scale,
                    zero_relative_normal_fluid_displacement=abs(s[1]-s[0])/displacement_scale,
                    free_inner_liner_traction=abs(liner(a)[3])/stress_scale)
    ms,mf = sol['masses']; n = sol['material']['n']; drag=sol['drag']
    tests = []
    for r in [b+mp.mpf('.01'),b+mp.mpf('.1'),b+1,b+4]:
        state=soil(r)
        stress_div=mp.diff(lambda rr:soil(rr)[3],r)+(state[3]-state[4])/r
        gradient_p=mp.diff(lambda rr:soil(rr)[2],r)
        mixture=stress_div+omega**2*(ms*state[0]+mf*state[1])
        fluid=-n*gradient_p-1j*omega*drag*(state[0]-state[1])+omega**2*mf*state[1]
        mixture_scale=max(abs(stress_div),abs(omega**2*(ms*state[0]+mf*state[1])),mp.mpf('1e-30'))
        fluid_scale=max(abs(n*gradient_p),abs(omega*drag*(state[0]-state[1])),abs(omega**2*mf*state[1]),mp.mpf('1e-30'))
        tests.append(dict(region='soil',r_m=float(r),mixture_relative=float(abs(mixture)/mixture_scale),fluid_relative=float(abs(fluid)/fluid_scale)))
    for r in [a+(b-a)*mp.mpf('.2'),a+(b-a)*mp.mpf('.8')]:
        state=liner(r)
        stress_div=mp.diff(lambda rr:liner(rr)[3],r)+(state[3]-state[4])/r
        inertia=sol['liner']['density_kg_m3']*omega**2*state[0]
        tests.append(dict(region='liner',r_m=float(r),relative=float(abs(stress_div+inertia)/max(abs(stress_div),abs(inertia)))))
    report=dict(arbitrary_precision_digits=sol['digits'],boundary_relative={k:float(v) for k,v in boundary.items()},independent_differentiated_PDE_checks=tests,
                pore_pressure_at_wall_Pa=[float(s[2].real),float(s[2].imag)],
                interface_total_radial_stress_Pa=[float(s[3].real),float(s[3].imag)],
                interface_radial_displacement_m=[float(s[0].real),float(s[0].imag)],
                compressional_wavenumbers_per_m=[[float(k.real),float(k.imag)] for k,_ in sol['modes']])
    assert max(boundary.values())<mp.mpf('1e-30')
    assert max(v for t in tests for k,v in t.items() if k.endswith('relative'))<1e-25, tests
    return report


if __name__=='__main__':
    material=json.loads((ROOT/'UW_Q8_SAT_sealed_h025_native_manifest.json').read_text())['material']
    liner=dict(E_Pa=2.6e10,nu=.2,density_kg_m3=2500.)
    reports=[];fields=[]
    for digits in [50,80]:
        sol=solve(material,liner,digits=digits)
        reports.append(audit(sol))
        fields.append([sol[region](mp.mpf(str(r))) for region,r in [('lining',1.925),('lining',1.975),('soil',2.01),('soil',2.1),('soil',3),('soil',6)]])
    difference=max(abs(x-y) for a,b in zip(fields[0],fields[1]) for x,y in zip(a,b))
    assert difference<mp.mpf('1e-25')
    report=dict(authors=['Nitin Tiwari','Antonio Bobet'],checks=reports,precision_pair_maximum_absolute_field_change=float(difference),
                scope='Independent axisymmetric harmonic full-space coupled U-W soil / bonded elastic liner reference; inner traction zero, relative normal fluid motion zero at outer liner wall. Fast-P regular J0 incident field plus outgoing fast/slow Hankel fields. No free surface, Rayleigh excitation, absorber or native FE result. This prepares a canonical dynamic interface benchmark; it is not production validation.',
                special_function_identity_sources=['https://dlmf.nist.gov/10.6','https://dlmf.nist.gov/10.27.E8'],
                dependency='mpmath==1.3.0 in project-local .reference_env; NumPy reused from system environment')
    (ROOT/'axisymmetric_liner_reference_audit.json').write_text(json.dumps(report,indent=2))
    print('Reference boundary/PDE checks passed at50/80digits; maximum field change',float(difference))
