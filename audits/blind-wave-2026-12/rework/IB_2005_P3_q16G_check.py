import sympy as sp, numpy as np
from scipy.special import jn_zeros
r,ph,mu,E,hb,rho=sp.symbols('r phi mu E hbar rho',positive=True); m=sp.symbols('m',integer=True)
R=sp.Function('R'); k=sp.sqrt(2*mu*E)/hb
# the ODE follows from TISE: substitute psi=J_m(kr)e^{im phi} and test numerically
psi=sp.besselj(m,k*r)*sp.exp(sp.I*m*ph)
res=-hb**2/(2*mu)*(sp.diff(psi,r,2)+sp.diff(psi,r)/r+sp.diff(psi,ph,2)/r**2)-E*psi
for mm in (0,1,3): assert abs(sp.N(res.subs(m,mm).subs({r:.7,ph:.3,mu:1.3,E:2.1,hb:.9})))<1e-10
# series
A={0:sp.Integer(1),1:0}
for j in range(0,14): A[j+2]=-A[j]/sp.Integer(j+2)**2
S=sum(A[j]*rho**j for j in range(16))
rem=sp.expand(sp.diff(S,rho,2)+sp.diff(S,rho)/rho+S)
assert all(rem.coeff(rho,j)==0 for j in range(-1,14))
assert sp.expand(S-sp.series(sp.besselj(0,rho),rho,0,16).removeO())==0
print('A2,A4 =',A[2],A[4]); P=1+A[2]*rho**2+A[4]*rho**4
print('truncation:',sp.factor(P),' positive roots',sp.solve(P,rho))
# finite-difference ground state of the disc (m=0,1), hbar=mu=a=1
def g(mm,N=1500):
    h=1/N; x=(np.arange(N)+.5)*h
    d=np.ones(N)*2/h**2+mm**2/x**2; up=np.arange(1,N)*h; off=-up/(h*h*np.sqrt(x[:-1]*x[1:]))
    d[-1]+=1/h**2*(1+0*h)   # ghost point: R=0 at wall
    from scipy.linalg import eigh_tridiagonal
    return eigh_tridiagonal(d,off,select='i',select_range=(0,0))[0][0]/2
e0,e1=g(0),g(1); z=jn_zeros(0,1)[0]
print('numerical E(m=0),E(m=1):',e0,e1,' j01^2/2 =',z*z/2,' estimate 4, ratio',4/(z*z/2)); assert abs(e0-z*z/2)<1e-2 and e0<e1
