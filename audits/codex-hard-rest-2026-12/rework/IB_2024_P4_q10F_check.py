"""Checks: partials of r^2 sin(1/r); discontinuity; differentiability quotient; unbounded partials of the counterexample."""
import sympy as sp, numpy as np
x,y=sp.symbols('x y',real=True); r=sp.sqrt(x**2+y**2)
f=r**2*sp.sin(1/r)
for v in (x,y):
    assert sp.simplify(sp.diff(f,v)-(2*v*sp.sin(1/r)-v/r*sp.cos(1/r)))==0
D1=sp.lambdify((x,y),sp.diff(f,x)); D2=sp.lambdify((x,y),sp.diff(f,y))
n=10.0**np.arange(1,6)
print("D1 f(1/(2pi n),0):",D1(1/(2*np.pi*n),0)); print("D1 f(1/((2n+1)pi),0):",D1(1/((2*n+1)*np.pi),0))
assert np.allclose(D1(1/(2*np.pi*n),0),-1,atol=1e-6) and np.allclose(D1(1/((2*n+1)*np.pi),0),1,atol=1e-6)
assert np.allclose(D2(0,1/(2*np.pi*n)),-1,atol=1e-6)
F=sp.lambdify((x,y),f); rng=np.random.default_rng(0)
for s in 10.0**-np.arange(1,7):
    h=s*rng.normal(size=(2,1000)); assert np.max(np.abs(F(*h))/np.hypot(*h)**2)<=1+1e-9
# counterexample f=g(x)+g(y), g=t^2 sin(1/t^2)
t=sp.symbols('t',real=True); g=t**2*sp.sin(1/t**2); dg=sp.diff(g,t)
for N in (1,10,1000):
    v=sp.simplify(dg.subs(t,1/sp.sqrt(2*sp.pi*N))); assert sp.simplify(v+2*sp.sqrt(2*sp.pi*N))==0
    print("g'(1/sqrt(2 pi",N,")) =",v)
print("g(h)/h ->",sp.limit(g/t,t,0)); assert sp.limit(g/t,t,0)==0
print("ALL OK")
