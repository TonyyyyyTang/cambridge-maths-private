import sympy as sp, numpy as np
x,A,C,x0=sp.symbols('x A C x0',real=True)
y=A*sp.sinh(x)+C*sp.sin(x); z=A*sp.sinh(x)-C*sp.sin(x)
assert sp.simplify(y.diff(x,2)-z)==0 and sp.simplify(z.diff(x,2)-y)==0 and y.subs(x,0)==0==z.subs(x,0)
# dimension of the solution space: 4x4 system, initial data y=z=0 leaves 2
M=np.array([[0,1,0,0],[0,0,1,0],[0,0,0,1],[1,0,0,0]],float)  # state (y,y',z,z')
from scipy.linalg import expm
# map (y'(0),z'(0)) -> (y'(X),z'(X)); singular exactly when nontrivial free solutions exist
def D(X):
    E=expm(M*X); return np.linalg.det(E[np.ix_([1,3],[1,3])])
X=np.linspace(0.01,12,4000); d=np.array([D(t) for t in X])
from scipy.optimize import brentq
r=[brentq(D,X[i],X[i+1]) for i in range(len(X)-1) if d[i]*d[i+1]<0]
print('roots/pi:',np.array(r)/np.pi); assert np.allclose(np.array(r)/np.pi,np.arange(len(r))+.5)
assert np.allclose(d,np.cosh(X)*np.cos(X),rtol=1e-6)
for n in range(4):
    X0=(n+sp.Rational(1,2))*sp.pi; s=C*sp.sin(x)
    J=lambda y,z: sp.simplify(sp.integrate(sp.expand(y.diff(x)**2+z.diff(x)**2+2*y*z),(x,0,X0)))
    assert J(s,-s)==0
    e,f=x*sp.exp(-x),x**2   # variations vanishing at 0 only
    t=sp.symbols('t'); v=sp.diff(J(s+t*e,-s+t*f),t).subs(t,0); assert abs(sp.N(v.subs(C,2)))<1e-10
print('first variation zero for variations free at x0; J=0. PASS')
