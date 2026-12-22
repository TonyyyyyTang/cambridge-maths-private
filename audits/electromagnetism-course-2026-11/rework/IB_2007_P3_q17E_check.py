"""Blind-audit check, IB/2007/P3/q17E."""
import sympy as sp, numpy as np
r,a,V,e,u=sp.symbols('r a V epsilon u',positive=True); lam=sp.symbols('lambda',positive=True); d=sp.symbols('delta',positive=True)
p1=V*sp.log(r/a)/sp.log(lam); p2=V*sp.log(2*a/r)/sp.log(2/lam)
for p in(p1,p2): assert sp.simplify(sp.diff(r*sp.diff(p,r),r))==0
z=lambda q: sp.simplify(sp.expand_log(q,force=True))==0
assert z(p1.subs(r,a)) and z(p2.subs(r,2*a)) and z(p1.subs(r,lam*a)-V) and z(p2.subs(r,lam*a)-V)
Q=2*sp.pi*lam*a*e*(sp.diff(p1,r)-sp.diff(p2,r)).subs(r,lam*a)     # eps*(E_out-E_in) on both faces
C=2*sp.pi*e*sp.log(2)/(sp.log(lam)*sp.log(2/lam)); assert z(Q/V-C)
# energy definition gives the same C
W=e/2*(sp.integrate(sp.diff(p1,r)**2*2*sp.pi*r,(r,a,lam*a))+sp.integrate(sp.diff(p2,r)**2*2*sp.pi*r,(r,lam*a,2*a)))
assert z(2*W/V**2-C)
assert sp.limit(C.subs(lam,1+d)*d,d,0)==2*sp.pi*e
f=lambda x: np.log(2)/(np.log(x)*np.log(2/x))                      # C/(2 pi eps)
for q in(1e-3,1e-4): assert abs(f(1+q)-(1/q+.5+1/np.log(2)))<2*q*10
Cu=2*sp.pi*e*sp.log(2)/(u*(sp.log(2)-u))
assert sp.simplify(sp.diff(Cu,u).subs(u,sp.log(2)/2))==0 and sp.simplify(sp.diff(Cu,u,2).subs(u,sp.log(2)/2)*sp.log(2)**3/(64*sp.pi*e)-1)==0
assert sp.simplify(Cu.subs(u,sp.log(2)/2)-8*sp.pi*e/sp.log(2))==0
g=np.linspace(1.0005,1.9995,200001); k=np.argmin(f(g)); assert abs(g[k]-2**.5)<1e-4 and np.all(np.diff(f(g))[:k-1]<0) and np.all(np.diff(f(g))[k+1:]>0)
print("PASS IB/2007/P3/q17E: potentials, capacitance (charge and energy), small-delta limit, minimum at sqrt(2)")
