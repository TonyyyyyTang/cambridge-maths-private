"""Blind-audit check, IB/2010/P1/q16C."""
import sympy as sp, numpy as np
r,a,p,q,V,e=sp.symbols('r a p q V epsilon',positive=True)            # b=a+p, c=a+p+q enforces a<b<c
b,c=a+p,a+p+q
f1=V*sp.log(r/a)/sp.log(b/a); f2=V*sp.log(c/r)/sp.log(c/b)
z=lambda x: sp.simplify(sp.expand_log(x,force=True))==0
for f in(f1,f2): assert sp.simplify(sp.diff(r*sp.diff(f,r),r))==0
assert f1.subs(r,a)==0 and f2.subs(r,c)==0 and z(f1.subs(r,b)-V) and z(f2.subs(r,b)-V)
lam=2*sp.pi*b*e*(sp.diff(f1,r)-sp.diff(f2,r)).subs(r,b)
C=2*sp.pi*e*sp.log(c/a)/(sp.log(b/a)*sp.log(c/b)); assert z(lam/V-C)
W=e/2*sum(sp.integrate(sp.diff(f,r)**2*2*sp.pi*r,(r,*l)) for f,l in((f1,(a,b)),(f2,(b,c))))
assert z(W-C*V**2/2)
# induced charges on the earthed cylinders cancel the middle charge
qa=-2*sp.pi*a*e*sp.diff(f1,r).subs(r,a); qc=2*sp.pi*c*e*sp.diff(f2,r).subs(r,c); assert z(qa+qc+lam)
# minimisation with x=ln(b/a), l=ln(c/a)
x,l=sp.symbols('x l',positive=True); w=sp.pi*e*V**2*l/(x*(l-x))
assert sp.solve(sp.diff(w,x),x)==[l/2]
assert sp.simplify(sp.diff(w,x,2).subs(x,l/2)-32*sp.pi*e*V**2/l**3)==0 and sp.simplify(w.subs(x,l/2)-4*sp.pi*e*V**2/l)==0
for A,Cc in((1.,2.),(1.,50.),(.3,.31)):
    B=np.geomspace(A,Cc,200003)[1:-1]; F=np.log(Cc/A)/(np.log(B/A)*np.log(Cc/B)); k=F.argmin()
    assert abs(B[k]/np.sqrt(A*Cc)-1)<1e-4 and F[0]>F[k]*100 and F[-1]>F[k]*100
print("PASS IB/2010/P1/q16C: potential, charge, capacitance, field energy, global minimum at b=sqrt(ac)")
