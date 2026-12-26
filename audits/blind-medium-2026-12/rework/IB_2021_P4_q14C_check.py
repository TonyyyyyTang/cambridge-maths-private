import sympy as sp, numpy as np
from math import erf, sqrt, pi
x = sp.symbols('x', real=True); t, D = sp.symbols('t D', positive=True)
g = sp.exp(-x**2/(4*D*t))/sp.sqrt(t)
assert sp.simplify(sp.diff(g,t)-D*sp.diff(g,x,2)) == 0
assert sp.simplify(sp.integrate(g,(x,-sp.oo,sp.oo))-2*sp.sqrt(sp.pi*D)) == 0
s = 2*sp.sqrt(D*t); u = (sp.erf((1-x)/s)+sp.erf((1+x)/s))/2
assert sp.simplify(sp.diff(u,t)-D*sp.diff(u,x,2)) == 0
print("PDE and normalisation verified symbolically")
U = lambda X, T: .5*(erf((1-X)/(2*sqrt(T)))+erf((1+X)/(2*sqrt(T))))
# independent explicit finite-difference solution, D=1
L, h = 12, .02; X = np.arange(-L, L+h/2, h); v = (np.abs(X) < 1-1e-9).astype(float); v[np.abs(np.abs(X)-1) < 1e-9] = .5
k = .4*h*h; T = 0; targets = [.05, .25, 1.0]
for tt in targets:
    n = round((tt-T)/k)
    for _ in range(n): v[1:-1] += .4*(v[2:]-2*v[1:-1]+v[:-2])
    T += n*k; e = max(abs(v-np.array([U(a, T) for a in X])))
    print("finite-difference max error t=%.3f: %.1e, area %.6f" % (T, e, v.sum()*h)); assert e < 2e-3
print("small t:", U(.9,1e-5), U(1,1e-5), U(1.1,1e-5))
print("Dt      x=0    0.5    1.0    1.5    2.0    3.0")
for T in (.01,.05,.25,1,4): print("%.2f " % T, *("%.3f " % U(a,T) for a in (0,.5,1,1.5,2,3)))
