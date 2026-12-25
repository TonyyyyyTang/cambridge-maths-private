import sympy as sp, numpy as np
from scipy.integrate import solve_ivp
x,y=sp.symbols('x y',positive=True)
r=sp.sqrt(x**2+y); u=sp.sin(x)+sp.cos(r)-sp.sin(r)
assert sp.simplify(sp.diff(u,x)-2*x*sp.diff(u,y)-sp.cos(x))==0
assert sp.simplify(u.subs(y,0)-sp.cos(x))==0
f=sp.lambdify((x,y),u); rng=np.random.default_rng(1)
for _ in range(30):   # integrate characteristic from (X,Y) to y=0, independent of formula
    X,Y=rng.uniform(0,3,2)
    ev=lambda t,z:z[1]; ev.terminal=True; ev.direction=-1
    s=solve_ivp(lambda t,z:[1,-2*z[0],np.cos(z[0])],[0,10],[X,Y,0],events=ev,rtol=1e-10,atol=1e-12)
    xe,_,I=s.y_events[0][0]
    assert abs(np.cos(xe)-I-f(X,Y))<1e-7
print("PDE, boundary data, and 30 numerically integrated characteristics agree")
