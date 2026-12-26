import sympy as sp, numpy as np
from scipy.optimize import brentq
from scipy.linalg import eigh
x=sp.symbols('x'); p,q,r,u,v=[sp.Function(n)(x) for n in 'pqruv']
L=lambda y: y.diff(x,4)+p*y.diff(x,2)+q*y.diff(x)+r*y
W=u*v.diff(x)-v*u.diff(x)
J=u*v.diff(x,3)-u.diff(x)*v.diff(x,2)+u.diff(x,2)*v.diff(x)-u.diff(x,3)*v+p*W
assert sp.simplify(sp.expand(u*L(v)-v*L(u)-J.diff(x)-(q-p.diff(x))*W))==0; print("(a) Lagrange identity ok")
# (b) Galerkin with (1-t^2)^2 t^k on [-1,1], p=-(2+sin 3t)
t,w=np.polynomial.legendre.leggauss(80); Po=np.polynomial.Polynomial
def B(k): return Po([1,0,-1])**2*Po.basis(k)
def eigs(pf,c=1.,n=12):
    b=[B(k) for k in range(n)]; ww=w
    f=[np.array([g.deriv(m)(t)/c**m if m else g(t) for g in b]) for m in (0,1,2)]
    K=(f[2]*ww)@f[2].T-(f[1]*ww*pf(c*t))@f[1].T; M=(f[0]*ww)@f[0].T
    return eigh(K,M,eigvals_only=True)
e=eigs(lambda s:-(2+np.sin(3*s))); print("(b) lowest eigenvalues",e[:3]); assert e[0]>0
# (c)
F=lambda c:np.cos(c)*np.sinh(c)+np.sin(c)*np.cosh(c); G=lambda c:np.cos(c)*np.sinh(c)-np.sin(c)*np.cosh(c)
g=np.linspace(1e-3,np.pi-1e-9,400001)
nF=np.sum(np.diff(np.sign(F(g)))!=0); nG=np.sum(np.diff(np.sign(G(g)))!=0)
c0=brentq(F,2,3); print("(c) roots in (0,pi): plus",nF,"minus",nG," c =",c0); assert (nF,nG)==(1,0)
lam=eigs(lambda s:0*s,c0)[0]; print("lowest eigenvalue on [-c,c]:",lam); assert abs(lam-1)<1e-6
c1=brentq(G,3.2,4.5); l2=eigs(lambda s:0*s,c1)[1]; print("minus sign, next root",c1,"second eigenvalue",l2); assert abs(l2-1)<1e-6
print("PASS")
