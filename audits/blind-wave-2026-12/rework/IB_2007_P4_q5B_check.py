import sympy as sp, numpy as np
from scipy.special import erf
x,t,s,c=sp.symbols('x t s c',positive=True)
X,Et=sp.symbols('xi eta')
# chain rule on a generic non-solution: y_tt-c^2 y_xx = -4c^2 Y_{xi eta}
Y=X**3*Et**2+sp.sin(X*Et)+sp.exp(X-2*Et)
sub={X:x+c*t,Et:x-c*t}
yy=Y.subs(sub,simultaneous=True)
assert sp.simplify(sp.expand(sp.diff(yy,t,2)-c**2*sp.diff(yy,x,2)+4*c**2*sp.diff(Y,X,Et).subs(sub,simultaneous=True)))==0
for p in (sp.cos(3*s),s**3-s,s*sp.exp(-s)):
    y=sp.integrate(p,(s,x-c*t,x+c*t))/(2*c)
    assert sp.simplify(sp.diff(y,t,2)-c**2*sp.diff(y,x,2))==0
    assert sp.simplify(y.subs(t,0))==0 and sp.simplify(sp.diff(y,t).subs(t,0)-p.subs(s,x))==0
# independent finite-difference solution of the PDE
C=1.7; g=np.linspace(-15,15,6001); h=g[1]-g[0]; dt=.5*h/C; r=.25
psi=np.exp(-g**2); a=np.zeros_like(g); lap=lambda z:np.concatenate(([0],z[2:]-2*z[1:-1]+z[:-2],[0]))
b=dt*psi+dt/6*r*lap(psi)
N=int(2.5/dt)
for _ in range(N-1): a,b=b,2*b-a+r*lap(b)
T=N*dt; ex=np.sqrt(np.pi)/(4*C)*(erf(g+C*T)-erf(g-C*T))
err=np.max(np.abs(b-ex)); assert err<1e-4
print("PASS: chain rule, PDE+data for 3 psi, finite-difference max error",err)
