"""Moment identities for a localised div-free current; far field of a non-planar current polygon."""
import sympy as sp, numpy as np
x,y,z=X=sp.symbols('x y z',real=True); r2=x*x+y*y+z*z
P=[1+x+y*z,2+x*y,3+z**2+y]; G=sp.exp(-r2); F=[p*G for p in P]
curl=lambda f:[sp.diff(f[2],y)-sp.diff(f[1],z),sp.diff(f[0],z)-sp.diff(f[2],x),sp.diff(f[1],x)-sp.diff(f[0],y)]
j=curl(F)
def mom(n): return sp.S(0) if n%2 else sp.gamma(sp.Rational(n+1,2))
def integ(e):
    p=sp.Poly(sp.expand(sp.simplify(e/G)),x,y,z); return sp.simplify(sum(c*mom(a)*mom(b)*mom(d) for (a,b,d),c in p.terms()))
assert all(integ(c)==0 for c in j)
M=sp.Matrix(3,3,lambda i,k:integ(X[i]*j[k])); assert sp.simplify(M+M.T)==sp.zeros(3); assert M!=sp.zeros(3)
m=[integ(c)/2 for c in sp.Matrix(X).cross(sp.Matrix(j))]
assert all(sp.simplify(M[k,i]-sum(sp.LeviCivita(k,i,l)*m[l] for l in range(3)))==0 for i in range(3) for k in range(3))
print("int j=0; int x_i j_k antisymmetric; int x_k j_i = eps_kil m_l; m =",m)
ms=sp.Matrix(sp.symbols('m1:4')); r=sp.sqrt(r2); Xv=sp.Matrix(X)
Bs=sp.Matrix(curl(list(ms.cross(Xv)/r**3)))-(3*Xv*ms.dot(Xv)/r**5-ms/r**3)
assert all(sp.simplify(c)==0 for c in Bs); print("curl(m x x/r^3) = 3x(m.x)/r^5 - m/r^3: OK")
V=np.array([[0,0,0],[1,0,.2],[1.3,1,-.4],[.2,.8,.9]],float); g,w=np.polynomial.legendre.leggauss(24)
S=[];W=[]
for a,b in zip(V,np.roll(V,-1,0)):
    for t,wt in zip(g,w): S.append((a+b)/2+(b-a)/2*t); W.append((b-a)/2*wt)
S=np.array(S);W=np.array(W); mm=.5*np.cross(S,W).sum(0); n=np.array([.3,-.5,.8]); n/=np.linalg.norm(n)
print("closed non-planar loop, relative errors (should fall like 1/r):")
prev=None
for R in (10,100,1000):
    p=R*n; d=p-S; dn=np.linalg.norm(d,axis=1)[:,None]
    A=((W/dn)).sum(0); B=(np.cross(W,d)/dn**3).sum(0)
    A0=np.cross(mm,p)/R**3; B0=3*p*(mm@p)/R**5-mm/R**3
    e=(np.linalg.norm(A-A0)/np.linalg.norm(A0),np.linalg.norm(B-B0)/np.linalg.norm(B0)); print(R,e)
    if prev: assert all(7<q/s<13 for q,s in zip(prev,e))
    prev=e
