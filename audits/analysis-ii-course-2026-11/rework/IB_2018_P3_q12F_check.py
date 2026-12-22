import sympy as sp, numpy as np
x=sp.symbols('x',real=True); n=sp.symbols('n',positive=True,integer=True)
d=sp.expand((x+1/n)**2-x**2)
assert sp.simplify(d-(2*x/n+1/n**2))==0
assert sp.simplify(d.subs(x,n)-(2+1/n**2))==0      # sup >= 2 for every n: not uniform
# (b)(i) on a uniformly continuous, unbounded, non-Lipschitz example: sqrt|x|, modulus sqrt(h)
X=np.concatenate([np.linspace(-5,5,200001),np.linspace(-1e6,1e6,200001)])
for k in (1,10,100,1000):
    assert np.max(np.abs(np.sqrt(np.abs(X+1/k))-np.sqrt(np.abs(X))))<=np.sqrt(1/k)+1e-9
# Dini on [0,1]: f_n = x + x^n(1-x) decreases to x; max of difference is n^n/(n+1)^(n+1)
T=np.linspace(0,1,100001); prev=None; sups=[]
for k in range(1,300):
    F=T+T**k*(1-T)
    if prev is not None: assert np.all(F<=prev+1e-15)
    prev=F; sups.append(np.max(F-T)); assert abs(sups[-1]-(k/(k+1))**k/(k+1))<1e-7
assert sups[-1]<2e-3
# continuity of the limit and compactness are needed: x^n
for k in (5,50,500):
    assert abs((0.5**(1/k))**k-0.5)<1e-9           # sup over [0,1) stays >=1/2
print("PASS counterexample f(x)=x, uniform translation bound, Dini illustration and necessity of hypotheses")
