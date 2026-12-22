"""Blind-audit check for IB/2013/P3/q17D: moving rectangle, flux rule, mechanical power."""
import sympy as sp
x,y,z,t=sp.symbols('x y z t',real=True); b=sp.symbols('b',positive=True)
f=sp.Function('f')(x,t); a=sp.Function('a')(t); phi=sp.Function('phi')(x,y,z,t)
Bz=sp.diff(f,x)
curl=lambda F:[sp.diff(F[2],y)-sp.diff(F[1],z),sp.diff(F[0],z)-sp.diff(F[2],x),sp.diff(F[1],x)-sp.diff(F[0],y)]
E0=[sp.S(0),-sp.diff(f,t),sp.S(0)]
E=[E0[i]+sp.diff(phi,q) for i,q in enumerate((x,y,z))]
for F in (E0,E):
    cu=curl(F)
    assert sp.simplify(cu[0])==0 and sp.simplify(cu[1])==0 and sp.simplify(cu[2]+sp.diff(Bz,t))==0
# explicit test functions, all integrals evaluated directly from the definitions
fe=sp.sin(2*x+t)*sp.exp(-t/3)+x**3*t**2/5+x*t; ae=2+sp.sin(t)/2+t/5
pe=x**2*y*sp.cos(t)+sp.exp(x)*y**2*t+z*x
Be=sp.diff(fe,x)
Phi=sp.integrate(sp.integrate(Be,(x,0,ae)),(y,0,b))
assert sp.simplify(Phi-b*(fe.subs(x,ae)-fe.subs(x,0)))==0
Ee=[sp.diff(pe,x),-sp.diff(fe,t)+sp.diff(pe,y),sp.diff(pe,z)]
v=sp.Matrix([sp.diff(ae,t),0,0]); B=sp.Matrix([0,0,Be]); vB=v.cross(B)
at=lambda e,**k:e.subs({x:k.get('X',x),y:k.get('Y',y),z:0})
emf=(sp.integrate(at(Ee[0],Y=0),(x,0,ae))
    +sp.integrate(at(Ee[1]+vB[1],X=ae),(y,0,b))
    -sp.integrate(at(Ee[0],Y=b),(x,0,ae))
    -sp.integrate(at(Ee[1],X=0),(y,0,b)))
d=emf+sp.diff(Phi,t)
for t0 in (0.3,1.1,2.7):
    assert abs(sp.N(d.subs({t:t0,b:1.7})))<1e-9
    assert abs(sp.N(emf.subs({t:t0,b:1.7})))>1e-2
# force on moving side, unit current in +y direction there (anticlockwise)
F=b*sp.Matrix([0,1,0]).cross(B.subs(x,ae))
Pext=-(F.dot(v))
assert sp.simplify(Pext+b*sp.diff(ae,t)*Be.subs(x,ae))==0
# equals the motional part of the emf (unit current)
assert sp.simplify(Pext-b*vB[1].subs(x,ae))==0
print("PASS IB/2013/P3/q17D: Phi, E0, general E, flux rule, external power -b a' f_x(a,t)")
