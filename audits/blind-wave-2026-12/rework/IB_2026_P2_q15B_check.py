import sympy as sp, numpy as np
from scipy.linalg import eigh_tridiagonal
r,m,h,e,e0,al=sp.symbols('r m hbar e epsilon0 alpha',positive=True); E=sp.symbols('E')
psi=(1-al*r/2)*sp.exp(-al*r/2)
res=-h**2/(2*m*r**2)*sp.diff(r**2*sp.diff(psi,r),r)-e**2/(4*sp.pi*e0*r)*psi-E*psi
poly=sp.Poly(sp.expand(sp.simplify(res*sp.exp(al*r/2)*r)),r)
sol=sp.solve(poly.coeffs(),[E,al],dict=True); print("solutions of all coefficient equations:",sol)
a0=m*e**2/(4*sp.pi*e0*h**2); assert len(sol)==1 and sp.simplify(sol[0][al]-a0)==0
assert sp.simplify(sol[0][E]+h**2*a0**2/(8*m))==0 and sp.simplify(sol[0][E]+m*e**4/(128*sp.pi**2*e0**2*h**2))==0
print("norm integral",sp.integrate(4*sp.pi*r**2*psi**2,(r,0,sp.oo)),"(so A^2=alpha^3/(8 pi))")
# independent numerics: l=0 radial eigenvalues, alpha=1 (hbar=m=1): expect E1=-1/2, E2=-1/8
N=40000;R=60.;d=R/N;g=d*np.arange(1,N)
w=eigh_tridiagonal(1/d**2-1/g,np.full(N-2,-.5/d**2),select='i',select_range=(0,1))[0]; print("numeric s-levels",w); assert abs(w[1]+.125)<1e-5
x=sp.symbols('x',positive=True); f=(1-x/2)*sp.exp(-x/2)
print("stationary",sp.solve(sp.diff(f,x),x),f.subs(x,4),"inflection",sp.solve(sp.diff(f,x,2),x)); assert f.subs(x,4)==-sp.exp(-2)
k=206.77; F=lambda y:(1-y/2)*np.exp(-y/2)
y=np.linspace(1e-4,40*k,4_000_000); D=F(y)-F(y/k); D=np.where(np.abs(D)<1e-300,0,D); i=np.nonzero(np.diff(np.sign(D)))[0]; print("curves cross at alpha_mu r =",y[i],"; 2k =",2*k)
c=[1.602176634e-19,8.8541878128e-12,1.054571817e-34,1.883531627e-28]
A=c[3]*c[0]**2/(4*np.pi*c[1]*c[2]**2); print("1/alpha_mu =",1/A,"m; E =",-c[2]**2*A**2/8/c[3]/c[0],"eV")
