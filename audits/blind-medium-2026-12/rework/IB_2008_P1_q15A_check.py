from sympy import *
import numpy as np
from scipy.linalg import eigh_tridiagonal
r,m,h,e,ep=symbols('r m hbar e epsilon0',positive=True); l=symbols('ell',nonnegative=True)
b=m*e**2/(4*pi*ep*h**2*(l+1)); E=lambda l:-m*e**4/(32*pi**2*ep**2*h**2*(l+1)**2)
g=r**l*exp(-b*r)
res=-h**2/(2*m*r**2)*diff(r**2*diff(g,r),r)-e**2*g/(4*pi*ep*r)+h**2*l*(l+1)/(2*m*r**2)*g-E(l)*g
assert simplify(res/g)==0
nu=m*e**4*(2*l+3)/(64*pi**3*ep**2*h**3*(l+1)**2*(l+2)**2)
assert simplify((E(l+1)-E(l))/(2*pi*h)-nu)==0
# lowest for given ell: u=rg, hbar=m=e^2/4pi eps0=1, E=-1/(2(l+1)^2)
for L in range(4):
    N=20000;R=40.*(L+1);d=R/N;x=d*np.arange(1,N)
    w=eigh_tridiagonal(1/d**2-1/x+L*(L+1)/(2*x*x),-np.ones(N-2)/(2*d*d),select='i',select_range=(0,0))[0][0]
    print(L,w,-.5/(L+1)**2); assert abs(w+.5/(L+1)**2)<1e-5
f=float(nu.subs({l:0,m:9.1093837e-31,e:1.602176634e-19,ep:8.8541878e-12,h:1.054571817e-34}))
print("nu(2p->1s) Hz",f); assert abs(f-2.4674e15)<1e12
print("PASS")
