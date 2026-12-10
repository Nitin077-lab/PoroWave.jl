"""Independent 2-D full-Biot mechanical line-force reference, SI, exp(-i wt).
No imports from the FE solver. Fourier convention grad -> i xi; q=xi.xi.
Modified Bessel K evaluates outgoing Hankel functions without J+iY cancellation.
"""
import mpmath as mp

def material(kd,tau='1'):
    G=mp.mpf('1e7');nu=mp.mpf('.3');n=mp.mpf('.35');rs=mp.mpf('2650');rf=mp.mpf('1000')
    Kd=2*G*(1+nu)/(3*(1-2*nu));alpha=1-Kd/mp.mpf('36e9')
    M=1/(n/mp.mpf('2.2e9')+(alpha-n)/mp.mpf('36e9'))
    return dict(G=G,nu=nu,n=n,rhos=rs,rhof=rf,alpha=alpha,M=M,kD=mp.mpf(kd),g=mp.mpf('9.8'),tau=mp.mpf(tau))

def modes(m,omega):
    G=m['G'];a=m['alpha'];M=m['M'];rf=m['rhof'];n=m['n']
    Hd=2*G*(1-m['nu'])/(1-2*m['nu']);H=Hd+a*a*M
    rho=(1-n)*m['rhos']+n*rf;mass=rf*m['tau']/n;b=rf*m['g']/m['kD']
    gamma=mass*omega**2+1j*omega*b
    A=Hd*M;B=-H*gamma-rho*omega**2*M+2*a*M*rf*omega**2
    C=rho*omega**2*gamma-rf**2*omega**4
    disc=mp.sqrt(B*B-4*A*C)
    big=-(B+disc if abs(B+disc)>=abs(B-disc) else B-disc)/2
    q=sorted([big/A,C/big],key=abs)
    roots=[mp.sqrt(z) for z in q]
    roots=[z if z.imag>=0 else -z for z in roots]
    rhoeff=rho-rf**2*omega**2/gamma;qs=omega**2*rhoeff/G;ks=mp.sqrt(qs)
    if ks.imag<0:ks=-ks
    Au=[(M*q[j]-gamma)/(A*(q[j]-q[1-j])) for j in (0,1)]
    Aw=[-(a*M*q[j]-rf*omega**2)/(A*(q[j]-q[1-j])) for j in (0,1)]
    eta=-rf*omega**2/gamma
    return dict(m=m,omega=omega,Hd=Hd,H=H,rho=rho,gamma=gamma,A=A,B=B,C=C,q=q,k=roots,qs=qs,ks=ks,Au=Au,Aw=Aw,eta=eta)

def green_radial(k,r):
    # g=i H0^(1)(kr)/4=K0(-ikr)/(2pi), (-Delta-k^2)g=delta.
    z=-1j*k*r;g=mp.besselk(0,z)/(2*mp.pi)
    gp=1j*k*mp.besselk(1,z)/(2*mp.pi)
    gpp=-k*k*g-gp/r
    return g,gp,gpp

def fields(v,x,y,j=1):
    r=mp.sqrt(x*x+y*y)
    if r==0:raise ValueError('Singular source point is excluded')
    e=[x/r,y/r];m=v['m'];G=m['G'];a=m['alpha'];M=m['M']
    gs=green_radial(v['ks'],r);gp=[green_radial(k,r) for k in v['k']]
    def tensor_column(coeff,eta):
        pr=sum(coeff[z]/v['q'][z]*gp[z][1] for z in (0,1))-eta/(G*v['qs'])*gs[1]
        prr=sum(coeff[z]/v['q'][z]*gp[z][2] for z in (0,1))-eta/(G*v['qs'])*gs[2]
        return [eta/G*gs[0]*(i==j)-(prr*e[i]*e[j]+pr/r*((i==j)-e[i]*e[j])) for i in (0,1)]
    u=tensor_column(v['Au'],1);w=tensor_column(v['Aw'],v['eta'])
    p=-M*sum((a*v['Au'][z]+v['Aw'][z])*gp[z][1]*e[j] for z in (0,1))
    return u,[u[i]+w[i]/m['n'] for i in (0,1)],p,w

def symbol_checks(v):
    m=v['m'];w=v['omega'];a=m['alpha'];M=m['M'];rf=m['rhof'];G=m['G'];rho=v['rho'];ga=v['gamma']
    errors=[]
    for q in [mp.mpc('0'),mp.mpc('.3','.7'),*[(1+mp.mpc('.31','.27'))*z for z in v['q']]]:
        D=mp.matrix([[v['H']*q-rho*w*w,a*M*q-rf*w*w],[a*M*q-rf*w*w,M*q-ga]])
        z=mp.lu_solve(D,mp.matrix([1,0]));au=sum(v['Au'][j]/(q-v['q'][j]) for j in (0,1));aw=sum(v['Aw'][j]/(q-v['q'][j]) for j in (0,1))
        errors.append(max(abs(au-z[0]),abs(aw-z[1]))/max(abs(z[0]),abs(z[1])))
        DT=mp.matrix([[G*q-rho*w*w,-rf*w*w],[-rf*w*w,-ga]])
        zt=mp.lu_solve(DT,mp.matrix([1,0]));at=1/(G*(q-v['qs']))
        errors.append(max(abs(at-zt[0]),abs(v['eta']*at-zt[1]))/max(abs(zt[0]),abs(zt[1])))
    # Cancellation of the spurious q=0 Laplace pole in both tensor potentials.
    errors.append(abs(sum(v['Au'][j]/v['q'][j] for j in (0,1))-1/(G*v['qs']))/abs(1/(G*v['qs'])))
    errors.append(abs(sum(v['Aw'][j]/v['q'][j] for j in (0,1))-v['eta']/(G*v['qs']))/abs(v['eta']/(G*v['qs'])))
    for z in v['q']:
        errors.append(abs(v['A']*z*z+v['B']*z+v['C'])/(abs(v['A']*z*z)+abs(v['B']*z)+abs(v['C'])))
    return max(errors)

def pde_check(v,x,y):
    # Independent differentiation of the physical Green fields at a nonsingular point.
    u=lambda xx,yy:fields(v,xx,yy)[0]
    wr=lambda xx,yy:fields(v,xx,yy)[3]
    p=lambda xx,yy:fields(v,xx,yy)[2]
    m=v['m'];G=m['G'];lam=v['Hd']-2*G;om=v['omega'];a=m['alpha'];rf=m['rhof']
    div=lambda fun,xx,yy:sum(mp.diff(lambda t:fun(t,yy)[0],xx) if i==0 else mp.diff(lambda t:fun(xx,t)[1],yy) for i in (0,1))
    du=lambda xx,yy:div(u,xx,yy)
    errs=[]
    for i in (0,1):
        lap=mp.diff(lambda t:u(t,y)[i],x,2)+mp.diff(lambda t:u(x,t)[i],y,2)
        gd=mp.diff(lambda t:du(t,y),x) if i==0 else mp.diff(lambda t:du(x,t),y)
        gradp=mp.diff(lambda t:p(t,y),x) if i==0 else mp.diff(lambda t:p(x,t),y)
        terms=[G*lap,(lam+G)*gd,-a*gradp,v['rho']*om*om*u(x,y)[i],rf*om*om*wr(x,y)[i]]
        errs.append(abs(sum(terms))/sum(abs(t) for t in terms))
        terms=[gradp,-rf*om*om*u(x,y)[i],-v['gamma']*wr(x,y)[i]]
        errs.append(abs(sum(terms))/sum(abs(t) for t in terms))
    terms=[p(x,y)/m['M'],a*du(x,y),div(wr,x,y)]
    errs.append(abs(sum(terms))/sum(abs(t) for t in terms))
    return max(errs)
