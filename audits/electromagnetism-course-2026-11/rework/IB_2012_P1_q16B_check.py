import sympy as sp, math
from numpy.polynomial.legendre import leggauss
r,a,q,Q,e0,R=sp.symbols('r a q Q epsilon0 R',positive=True)
Eo=Q/(4*sp.pi*e0*r**2)
Vo=sp.integrate(Eo.subs(r,R),(R,r,sp.oo)); Vi=Vo.subs(r,a)
assert sp.simplify(Vo-Q/(4*sp.pi*e0*r))==0
assert sp.simplify(-Vo.diff(r)-Eo)==0 and sp.diff(Vi,r)==0
assert sp.simplify(sp.diff(r**2*Eo,r))==0                       # div E = 0 for r>a
assert sp.simplify(Eo.subs(r,a)-Q/(4*sp.pi*a**2)/e0)==0          # jump = sigma/eps0
U=sp.integrate(e0/2*Eo**2*4*sp.pi*r**2,(r,a,sp.oo))
assert sp.simplify(U-Q**2/(8*sp.pi*e0*a))==0
assert sp.simplify(sp.diff(U,Q)-Vi)==0
assert sp.simplify(sp.integrate(Vi.subs(Q,q),(q,0,Q))-U)==0      # work of assembly
assert sp.simplify(Q*Vi/2-U)==0
# direct Coulomb superposition over the shell, a=1, Q/(4 pi eps0)=1, field point on the axis at distance d
g,w=leggauss(200)
def direct(d):
    V=sum(wi/2/math.sqrt(1+d*d-2*d*u) for u,wi in zip(g,w))
    E=sum(wi/2*(d-u)/(1+d*d-2*d*u)**1.5 for u,wi in zip(g,w)); return V,E
for d in (0,.3,.7,1.5,3.):
    V,E=direct(d); ve,ee=(1,0) if d<1 else (1/d,1/d**2)
    assert abs(V-ve)<1e-10 and abs(E-ee)<1e-10
print("PASS: field, potential, U=Q^2/(8 pi eps0 a), dU/dQ=V(a), direct Coulomb superposition")
