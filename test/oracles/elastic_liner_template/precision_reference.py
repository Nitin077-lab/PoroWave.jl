"""Stand-alone arbitrary-precision elastic cavity limit oracle.
Independent Hankel soil + static annulus matrix exponential. Input: physical
parameters and incident boundary traces; no PoroWave or Biot helper imports.
Forces use exact matrix-exponential integrals, independently of RK4/quadrature.
"""
import json, sys
from pathlib import Path
import mpmath as mp
mp.mp.dps=int(sys.argv[3]) if len(sys.argv)>3 else 80

def real(x):
    return mp.mpf(x)  # JSON float's exact binary value, matching Julia input

def c(z):
    return mp.mpc(real(z[0]),real(z[1]))

def integration(A,t):
    block=mp.zeros(8)
    for i in range(4):
        for j in range(4): block[i,j]=A[i,j]
        block[i,i+4]=1
    e=mp.expm(block*t)
    return e[:4,4:8]

def liner(n,R,ri,E,nu):
    g=1/(2*(1+nu));lam=nu/((1+nu)*(1-2*nu));L=lam+2*g
    a=mp.matrix([[-lam/L,-mp.j*n*lam/L,1/L,0]])
    b=mp.matrix([[-mp.j*n,1,0,1/g]])
    hoop=lam*a+L*mp.matrix([[1,mp.j*n,0,0]])
    A=mp.matrix(4)
    A[0,:]=a;A[1,:]=b
    A[2,:]=hoop+mp.matrix([[0,0,0,-mp.j*n]])
    A[3,:]=-mp.j*n*hoop+mp.matrix([[0,0,0,-1]])
    t=mp.log(ri/R);T=mp.expm(-A*t)
    K=E/R*T[2:4,:2]*T[:2,:2]**-1
    I=integration(A,t);Iplus=integration(A+mp.eye(4),t)
    N=-E*R*hoop*I
    M=-E*R**2*hoop*(Iplus-(1+ri/R)/2*I)
    return K,N,M

def soil(n,R,G,lam,rho,omega):
    kp=omega/mp.sqrt((lam+2*G)/rho);ks=omega/mp.sqrt(G/rho)
    traces=[]
    for family,k in [('P',kp),('S',ks)]:
        z=k*R;h=mp.hankel1(n,z)
        f1=k*(mp.hankel1(n-1,z)-mp.hankel1(n+1,z))/(2*h)
        f2=k*k*(mp.hankel1(n-2,z)-2*h+mp.hankel1(n+2,z))/(4*h)
        if family=='P':
            traces.append([f1,mp.j*n/R,2*G*f2-lam*k*k,
                           2*G*mp.j*n*(f1/R-1/R**2)])
        else:
            traces.append([mp.j*n/R,-f1,2*G*mp.j*n*(f1/R-1/R**2),
                           G*(-f2+f1/R-n*n/R**2)])
    return mp.matrix(traces).T

request=json.loads(Path(sys.argv[1]).read_text())
R,ri,E,nu=map(real,[request['R'],request['ri'],request['El'],request['nul']])
cache={}
rows=[]
for case in request['cases']:
    n=case['n']
    if n not in cache: cache[n]=liner(n,R,ri,E,nu)
    K,N,M=cache[n]
    G,lam,rho,omega=map(real,[case['G'],case['lambda'],case['rho'],case['omega']])
    S=soil(n,R,G,lam,rho,omega)
    incident=list(map(c,case['incident']))
    u=mp.matrix(incident[:2]);t=mp.matrix(incident[2:4])
    if case['interface']=='bonded':
        q=mp.lu_solve(S[2:4,:]-K*S[:2,:],K*u-t)
        U=u+S[:2,:]*q;T=K*U
    else:
        if abs(n)==1: stiffness=mp.mpc(0);ratio=mp.j*n
        elif n==0: stiffness=K[0,0];ratio=mp.mpc(0)
        else: stiffness=K[0,0]-K[0,1]*K[1,0]/K[1,1];ratio=-K[1,0]/K[1,1]
        A=mp.matrix(2);A[0,:]=S[3,:];A[1,:]=S[2,:]-stiffness*S[0,:]
        q=mp.lu_solve(A,mp.matrix([-t[1],stiffness*u[0]-t[0]]))
        radial=u[0]+(S*q)[0];U=mp.matrix([radial,ratio*radial]);T=mp.matrix([stiffness*radial,0])
    state=mp.matrix([U[0]/R,U[1]/R,T[0]/E,T[1]/E])
    values=[U[0],(N*state)[0],(M*state)[0]]
    rows.append(dict(id=case['id'],values=[[float(mp.re(v)),float(mp.im(v))] for v in values],
                     decimal_values=[[str(mp.re(v)),str(mp.im(v))] for v in values]))
output=Path(sys.argv[2]);assert not output.exists()
output.write_text(json.dumps(dict(digits=mp.mp.dps,scope='elastic full-space, massless liner; supplied identical incident traces',cases=rows),indent=2)+'\n')
