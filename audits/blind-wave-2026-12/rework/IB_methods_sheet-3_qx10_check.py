import numpy as np, sympy as sp
from scipy.integrate import trapezoid
from scipy.optimize import brentq, minimize
# 1. first integral identity: d/dx(f-y'f_{y'}) = y' (f_y - d/dx f_{y'}) on sample f
x=sp.symbols('x'); Y=sp.Function('y')(x); u,p=sp.symbols('u p')
for f in (u*sp.sqrt(1+p**2), sp.exp(u*p)+u**3*p**2):
    S=lambda g:g.subs({u:Y,p:Y.diff(x)},simultaneous=True)
    d=sp.diff(S(f-p*sp.diff(f,p)),x)-Y.diff(x)*(S(sp.diff(f,u))-sp.diff(S(sp.diff(f,p)),x))
    assert sp.simplify(d)==0
# 2. root count of c sinh(a/c)=L
a,b,L=1.0,2.0,1.5
g=lambda c:c*np.sinh(a/c)-L
cs=np.geomspace(2e-3,1e3,200001); v=g(cs)
assert np.sum(np.sign(v[1:])!=np.sign(v[:-1]))==1 and np.all(np.diff(v)<0)
c=brentq(g,.01,100); y0=b-c*np.cosh(a/c)
# 3. direct constrained minimisation (hanging chain, no Euler-Lagrange input)
N=80; h=2*L/N
def nodes(t): return np.r_[-a,-a+np.cumsum(h*np.cos(t))],np.r_[b,b+np.cumsum(h*np.sin(t))]
def E(t): _,y=nodes(t); return h*np.sum((y[1:]+y[:-1])/2)
cons=[{'type':'eq','fun':lambda t:h*np.sum(np.cos(t))-2*a},{'type':'eq','fun':lambda t:h*np.sum(np.sin(t))}]
rng=np.random.default_rng(1)
r=minimize(E,np.linspace(-1,1,N)+.2*rng.normal(size=N),constraints=cons,method='SLSQP',options=dict(maxiter=800,ftol=1e-13))
X,Yn=nodes(r.x); err=np.max(np.abs(Yn-(y0+c*np.cosh(X/c))))
q=np.linspace(-a,a,200001); yy=y0+c*np.cosh(q/c); w=np.cosh(q/c)
print("c",c,"y0",y0,"length",trapezoid(w,q),"(2L=3)","PE catenary",trapezoid(yy*w,q),"PE numeric",r.fun)
print("max |chain - catenary|",err); assert r.success and err<2e-3
arch=2*b-yy; print("PE of c<0 arch",trapezoid(arch*w,q),"(larger)")
print("PASS")
