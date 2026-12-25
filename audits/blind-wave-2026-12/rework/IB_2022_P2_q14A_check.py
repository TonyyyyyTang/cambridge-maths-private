import sympy as sp, numpy as np
from scipy.integrate import quad
x,s,m=sp.symbols('x xi lambda',positive=True)
L=lambda y,m=m:y.diff(x,2)+(x+m)/(x+m+1)*y.diff(x)-y/(x+m+1)
assert sp.simplify(L(sp.exp(-x)))==0==sp.simplify(L(x+m))
A=-(x+m)/(s+m+1); B=-(s+m)/(s+m+1)*sp.exp(s-x)
assert sp.simplify(L(A))==0==sp.simplify(L(B))
assert sp.simplify((A-m*A.diff(x)).subs(x,0))==0 and sp.limit(B.subs({s:1,m:2}),x,sp.oo)==0
assert sp.simplify((A-B).subs(x,s))==0 and sp.simplify((B-A).diff(x).subs(x,s))==1
y=sp.exp(-x)*(x**2/2+3*x+2)
assert sp.simplify(L(y,2)+(x+3)*sp.exp(-x))==0
assert (y-2*y.diff(x)).subs(x,0)==0 and sp.limit(y,x,sp.oo)==0
F=lambda S:-(S+3)*np.exp(-S)
for X in(.0,.5,2.,5.):
    v=quad(lambda S:-(S+2)/(S+3)*np.exp(S-X)*F(S),0,X)[0]+quad(lambda S:-(X+2)/(S+3)*F(S),X,np.inf)[0]
    print(X,v,float(y.subs(x,X))); assert abs(v-float(y.subs(x,X)))<1e-8
print("ALL OK")
