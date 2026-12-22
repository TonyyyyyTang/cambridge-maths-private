import sympy as sp, numpy as np
from scipy.optimize import brentq
x,y=sp.symbols('x y',real=True)
c=x**2+y+sp.cos(x*y)
P=sp.Matrix([x,c]); J=P.jacobian([x,y])
assert P.subs({x:0,y:0})==sp.Matrix([0,1])
assert J.subs({x:0,y:0})==sp.eye(2)
assert sp.simplify(J.det()-(1-x*sp.sin(x*y)))==0
# local expansion g(x) = -x^2 + x^6/2 + O(x^10)
s=-x**2+x**6/2
ser=sp.series(c.subs(y,s)-1,x,0,10).removeO()
assert sp.expand(ser)==0
f=lambda X,Y:X*X+Y+np.cos(X*Y)-1
prev=None
for X in np.linspace(-.99,.99,397):
    Ys=np.linspace(-4,4,4001); v=f(X,Ys)
    assert np.all(np.diff(v)>0)            # strictly increasing in y when |x|<1
    r=brentq(lambda Y:f(X,Y),-4,4,xtol=1e-14)
    if abs(X)<.3: assert abs(r-(-X**2+X**6/2))<5*abs(X)**10+1e-12
    if prev is not None: assert abs(r-prev)<.1
    prev=r
# mean value inequality sampled on f(t)=(cos t, sin t), |Df|=1 (no equality form of MVT)
for a,b in np.random.default_rng(0).uniform(-9,9,(500,2)):
    assert np.hypot(np.cos(a)-np.cos(b),np.sin(a)-np.sin(b))<=abs(a-b)+1e-12
print("PASS IB/2023/P3/q11G: D(x,x^2+y+cos xy)=I at 0; unique root g(x)=-x^2+x^6/2+... for |x|<1")
