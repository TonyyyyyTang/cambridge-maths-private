import sympy as sp, numpy as np
from scipy.optimize import minimize
a,b,h=sp.symbols('a b h',positive=True); l=sp.symbols('l',real=True)
f=3*a*b+2*a*h+4*b*h
s=sp.solve([sp.diff(f+l*(a*b*h-3),v) for v in (a,b,h)]+[a*b*h-3],[a,b,h,l],dict=True); print(s)
assert len(s)==1 and s[0][a]==2 and s[0][b]==1 and s[0][h]==sp.Rational(3,2) and f.subs(s[0])==18
F=lambda u:3*np.exp(u[0]+u[1])+6*np.exp(-u[1])+12*np.exp(-u[0])
for st in ([0,0],[3,-2],[-2,3]):
    r=minimize(F,st,tol=1e-12); print(np.exp(r.x),3/np.exp(r.x.sum()),r.fun); assert abs(r.fun-18)<1e-8
