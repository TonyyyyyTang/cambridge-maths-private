import random, sympy as sp
random.seed(1)
# product metric axioms, with d_X=|.| on R and d_Y=bounded metric |.|/(1+|.|) on R (exact rationals)
F=sp.Rational
dX=lambda a,b:abs(a-b)
dY=lambda a,b:abs(a-b)/(1+abs(a-b))
d=lambda p,q:dX(p[0],q[0])+dY(p[1],q[1])
R=lambda:F(random.randint(-6,6),random.randint(1,4))
for _ in range(1500):
    p,q,r=[(R(),R()) for _ in range(3)]
    assert d(p,q)==d(q,p)>=0 and (d(p,q)==0)==(p==q)
    assert d(p,r)<=d(p,q)+d(q,r)
    assert dY(p[1],q[1])<=d(p,q)            # projection is 1-Lipschitz
# counterexample: F={xy=1}: 1/n in pi(F), 0 not in pi(F)
x,y=sp.symbols('x y',real=True)
assert sp.solve(sp.Eq(x*0,1),x)==[]
n=sp.symbols('n',positive=True)
assert sp.solve(sp.Eq(x/n,1),x)==[n] and sp.limit(1/n,n,sp.oo)==0
print("metric axioms, Lipschitz projection, hyperbola counterexample: OK")
