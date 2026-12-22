"""Blind audit checks for IB/2004/P3/q15G (spherical Pythagoras and its small-triangle limit)."""
import numpy as np, sympy as sp
a,b,l=sp.symbols('a b lambda',positive=True)
# symbolic: C=e3, CA along e1 (length b), CB along e2 (length a)
A=sp.Matrix([sp.sin(b),0,sp.cos(b)]); B=sp.Matrix([0,sp.sin(a),sp.cos(a)])
assert sp.simplify(A.dot(A)-1)==0 and sp.simplify(B.dot(B)-1)==0
assert sp.simplify(A.dot(B)-sp.cos(a)*sp.cos(b))==0
print("symbolic A.B = cos a cos b: ok")
# numeric: random C and tangent frame; right angle verified from tangent vectors; c by atan2
rng=np.random.default_rng(1); worst=0
for _ in range(2000):
    Q,_r=np.linalg.qr(rng.normal(size=(3,3))); C,u,v=Q.T
    aa,bb=rng.uniform(0.01,3.13,2)
    P=np.cos(bb)*C+np.sin(bb)*u; R=np.cos(aa)*C+np.sin(aa)*v
    tP=P-(P@C)*C; tR=R-(R@C)*C
    assert abs(tP@tR)<1e-12
    c=np.arctan2(np.linalg.norm(np.cross(P,R)),P@R)
    worst=max(worst,abs(np.cos(c)-np.cos(aa)*np.cos(bb)))
print("max |cos c - cos a cos b| over 2000 random right triangles:",worst); assert worst<1e-12
# limit: identity 2 sin^2(c/2) = 1 - cos(la)cos(lb), leading term, and c/l numerically
f=1-sp.cos(l*a)*sp.cos(l*b)
assert sp.simplify(sp.limit(f/l**2,l,0)-(a**2+b**2)/2)==0
print("series of 1-cos(la)cos(lb):",sp.series(f,l,0,6))
c=sp.acos(sp.cos(l*a)*sp.cos(l*b))
for aa,bb in [(0.7,1.9),(3,0.2),(1,1)]:
    r=[float(c.subs({a:sp.Rational(str(aa)),b:sp.Rational(str(bb)),l:sp.Rational(1,10**k)}).evalf(40)*10**k) for k in (1,2,3,4)]
    print(aa,bb,"c/lambda:",r,"target",np.hypot(aa,bb)); assert abs(r[-1]-np.hypot(aa,bb))<1e-6
print("all checks passed")
