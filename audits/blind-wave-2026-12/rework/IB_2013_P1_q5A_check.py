import sympy as sp, numpy as np
from scipy.integrate import solve_ivp
x,y,t,x0,y0=sp.symbols('x y t x0 y0',positive=True)
u,v=x,-y+t
assert sp.diff(u,x)+sp.diff(v,y)==0 and sp.diff(v,x)-sp.diff(u,y)==0
psi=x*(y-t)
assert sp.simplify(sp.diff(psi,y)-u)==0 and sp.simplify(-sp.diff(psi,x)-v)==0
f=lambda X,a,b: np.log(X/a)-1+(b+1)*a/X
for a,b in [(1,1),(2.,-3.),(-1.5,.7),(.3,-1.)]:
    for T in (3,-2.5):
        s=solve_ivp(lambda s,z:[z[0],-z[1]+s],[0,T],[a,b],rtol=1e-11,atol=1e-12,t_eval=np.linspace(0,T,30))
        assert np.max(np.abs(s.y[1]-f(s.y[0],a,b)))<1e-7
F=sp.log(x)-1+2/x
assert sp.solve(sp.diff(F,x),x)==[2] and sp.simplify(F.subs(x,2)-sp.log(2))==0
assert sp.solve(sp.diff(F,x,2),x)==[4] and F.subs(x,1)==1 and sp.diff(F,x).subs(x,1)==-1
print("PASS: div=curl=0, psi, pathline vs ODE integration (4 particles, both time directions), min (2,ln2), inflection x=4")
