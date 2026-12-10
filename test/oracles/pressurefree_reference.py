"""Independent arbitrary-precision pressure-free complex-density oracle.
Stand-alone. No Julia/PoroWave/production reference imports. Massless elastic
annulus uses the independent static matrix-exponential formulation, with exact
N/M integrals. Outgoing Hankel functions use mpmath directly; regular incident
Jn traces are recomputed here from the two specified potential amplitudes.
"""
import json,sys
from pathlib import Path
import mpmath as mp
mp.mp.dps=int(sys.argv[3])
def v(x): return mp.mpf(x)
def z(x): return mp.mpc(v(x[0]),v(x[1]))
def integral(A,t):
    block=mp.zeros(8)
    for i in range(4):
        for j in range(4):block[i,j]=A[i,j]
        block[i,i+4]=1
    return mp.expm(block*t)[:4,4:8]
def liner(n,R,ri,E,nu):
    g=1/(2*(1+nu));lam=nu/((1+nu)*(1-2*nu));L=lam+2*g
    a=mp.matrix([[-lam/L,-mp.j*n*lam/L,1/L,0]])
    b=mp.matrix([[-mp.j*n,1,0,1/g]])
    hoop=lam*a+L*mp.matrix([[1,mp.j*n,0,0]])
    A=mp.matrix(4);A[0,:]=a;A[1,:]=b
    A[2,:]=hoop+mp.matrix([[0,0,0,-mp.j*n]])
    A[3,:]=-mp.j*n*hoop+mp.matrix([[0,0,0,-1]])
    t=mp.log(ri/R);T=mp.expm(-A*t)
    K=E/R*T[2:4,:2]*T[:2,:2]**-1
    N=-E*R*hoop*integral(A,t)
    M=-E*R**2*hoop*(integral(A+mp.eye(4),t)-(1+ri/R)/2*integral(A,t))
    return K,N,M
def soil(n,R,G,lam,rho,om,regular):
    traces=[];fun=mp.besselj if regular else mp.hankel1
    for family,k in [('P',mp.sqrt(om**2*rho/(lam+2*G))),('S',mp.sqrt(om**2*rho/G))]:
        order=abs(n);x=k*R;h=fun(order,x)
        f1=k*(fun(order-1,x)-fun(order+1,x))/(2*h)
        f2=k*k*(fun(order-2,x)-2*h+fun(order+2,x))/(4*h)
        if family=='P':row=[f1,mp.j*n/R,2*G*f2-lam*k*k,2*G*mp.j*n*(f1/R-1/R**2)]
        else:row=[mp.j*n/R,-f1,2*G*mp.j*n*(f1/R-1/R**2),G*(-f2+f1/R-n*n/R**2)]
        traces.append(row)
    return mp.matrix(traces).T
request=json.loads(Path(sys.argv[1]).read_text());cache={};rows=[]
R,ri,E,nu=map(v,[request['R'],request['ri'],request['El'],request['nul']])
for case in request['cases']:
    n=case['n'];G,lam,por,rs,rf,tau,kD,g,om=map(v,[case[k] for k in ['G','lambda','porosity','rho_s','rho_f','tau','conductivity','gravity','omega']])
    rho=(1-por)*rs+por*rf;D=om**2*tau*rf/por+mp.j*om*rf*g/kD
    gamma=-om**2*rf/D;eff=rho+rf*gamma
    S=soil(n,R,G,lam,eff,om,False)
    inc=soil(n,R,G,lam,eff,om,True)*mp.matrix([z(q) for q in case['amplitudes']])
    u=inc[:2,:];t=inc[2:4,:]
    if not case['lined']:
        coeff=mp.lu_solve(S[2:4,:],-t);U=u+S[:2,:]*coeff
        values=[U[0],U[1],mp.mpc(0),mp.mpc(0)]
    else:
        if n not in cache:cache[n]=liner(n,R,ri,E,nu)
        K,N,M=cache[n]
        if case['interface']=='bonded':
            coeff=mp.lu_solve(S[2:4,:]-K*S[:2,:],K*u-t)
            U=u+S[:2,:]*coeff;T=K*U
        else:
            if abs(n)==1:stiff=mp.mpc(0);ratio=mp.j*n
            elif n==0:stiff=K[0,0];ratio=mp.mpc(0)
            else:stiff=K[0,0]-K[0,1]*K[1,0]/K[1,1];ratio=-K[1,0]/K[1,1]
            A=mp.matrix(2);A[0,:]=S[3,:];A[1,:]=S[2,:]-stiff*S[0,:]
            coeff=mp.lu_solve(A,mp.matrix([-t[1],stiff*u[0]-t[0]]))
            radial=(u+S[:2,:]*coeff)[0];U=mp.matrix([radial,ratio*radial]);T=mp.matrix([stiff*radial,0])
        state=mp.matrix([U[0]/R,U[1]/R,T[0]/E,T[1]/E])
        # Slip soil tangential motion differs from the liner motion.
        Us=u+S[:2,:]*coeff
        values=[Us[0],Us[1],(N*state)[0],(M*state)[0]]
    rows.append(dict(id=case['id'],values=[[float(mp.re(q)),float(mp.im(q))] for q in values],
        decimal_values=[[str(mp.re(q)),str(mp.im(q))] for q in values],
        effective_density=[str(mp.re(eff)),str(mp.im(eff))]))
output=Path(sys.argv[2]);assert not output.exists()
output.write_text(json.dumps(dict(digits=mp.mp.dps,cases=rows,scope='independent M=0 complex-density elasticity; massless liner; independently generated regular P/S incidence'),indent=2)+'\n')
