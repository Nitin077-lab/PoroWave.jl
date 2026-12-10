module IndependentInglis
# Exterior conformal-map elasticity reference, independent of PoroWave elements,
# meshes, stresses and boundary normals. Plane strain; tension positive.
# z=c*(zeta+m/zeta), c=(a+b)/2, m=(a-b)/(a+b).
# Potentials are obtained by imposing phi+z*conj(phi')+conj(psi)=0 on |zeta|=1.
# Wall stress is 4Re(phi'); it reduces to Kirsch for a=b and to
# sigma_yy*(1+2a/b) at the major-axis tip under remote y tension.
using LinearAlgebra

function potentials(z,a,b,stress)
    a>=b>0 || throw(ArgumentError("a>=b>0 required"))
    sx,sy,tau=stress;c=(a+b)/2;m=(a-b)/(a+b);A=(sx+sy)/4;B=(sy-sx)/2+im*tau;D=conj(B)+A*m
    zz=z/c;root=sqrt(complex(zz^2-4m));r1=(zz+root)/2;r2=(zz-root)/2
    zeta=abs(r1)>=abs(r2) ? r1 : r2
    abs(zeta)>=1-1e-10 || throw(ArgumentError("Point is inside the reference opening"))
    wp=c*(1-m/zeta^2);wpp=2c*m/zeta^3
    phi=c*(A*zeta-D/zeta);phiz=c*(A+D/zeta^2);phizz=-2c*D/zeta^3
    Phi=phiz/wp;Phi_prime=(phizz*wp-phiz*wpp)/wp^3
    H=(1+m*zeta^2)*(A*zeta^2+D);K=zeta*(zeta^2-m)
    Hp=2m*zeta*(A*zeta^2+D)+(1+m*zeta^2)*2A*zeta;Kp=3zeta^2-m
    psi=c*(conj(D)*zeta-A/zeta-H/K)
    psi_prime=c*(conj(D)+A/zeta^2-(Hp*K-H*Kp)/K^2)/wp
    (;phi,Phi,Phi_prime,psi,psi_prime,zeta)
end
function exact_field(x,y;a,b,G,nu,stress)
    G>0 && -1<nu<=.5 || throw(ArgumentError("Invalid elastic reference"))
    z=complex(x,y);v=potentials(z,a,b,stress)
    trace=4real(v.Phi);difference=2*(conj(z)*v.Phi_prime+v.psi_prime)
    sxx=(trace-real(difference))/2;syy=(trace+real(difference))/2;sxy=imag(difference)/2
    displacement=((3-4nu)*v.phi-z*conj(v.Phi)-conj(v.psi))/(2G)
    (;U=[real(displacement),imag(displacement)],stress=[sxx sxy;sxy syy],trace)
end
function wall_hoop(theta;a,b,stress)
    sx,sy,tau=stress;m=(a-b)/(a+b);A=(sx+sy)/4;B=(sy-sx)/2+im*tau
    4real((A*cis(2theta)+conj(B)+A*m)/(cis(2theta)-m))
end
end
