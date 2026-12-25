import sympy as sp, numpy as np
r,t,a,U=sp.symbols('r theta a U',positive=True); n=sp.symbols('n',integer=True,positive=True)
lap=lambda p: sp.simplify(sp.diff(r*sp.diff(p,r),r)/r+sp.diff(p,t,2)/r**2)
for p in (r**n*sp.cos(n*t),r**n*sp.sin(n*t),r**-n*sp.cos(n*t),r**-n*sp.sin(n*t),sp.log(r)): assert lap(p)==0
phi=U*(r+a**2/r)*sp.cos(t)
assert lap(phi)==0 and sp.simplify(sp.diff(phi,r).subs(r,a))==0
assert sp.simplify(sp.limit(sp.diff(phi,r),r,sp.oo)-U*sp.cos(t))==0
# independent numerics: finite differences for the cos(theta) mode g'' + g'/r - g/r^2 = 0, g'(1)=0, g'(R)=1-1/R^2 -> compare
from scipy.integrate import solve_ivp
s=solve_ivp(lambda x,y:[y[1],-y[1]/x+y[0]/x**2],[1,200],[1,0],rtol=1e-11,atol=1e-12,dense_output=True)
c=1/s.y[1,-1]; print('mode amplitude at r=a with unit far slope (expect ~2):',c)
assert abs(c-2)<1e-3
# equipotentials x = k r^2/(r^2+a^2), k=c/U: endpoints
x,y=sp.symbols('x y',real=True)
P=x*(1+1/(x**2+y**2))
ser=[sp.diff(P,x,2).subs({x:1,y:0}),sp.diff(P,y,2).subs({x:1,y:0}),sp.diff(P,x,y).subs({x:1,y:0}),sp.diff(P,x).subs({x:1,y:0}),sp.diff(P,y).subs({x:1,y:0})]
print('Hessian/gradient at the stagnation point (a=U=1):',ser); assert ser==[2,-2,0,0,0]
for k in(0.5,1,1.5,2,2.5,3):
    pts=[(k*R*R/(R*R+1),np.sqrt(max(R*R-(k*R*R/(R*R+1))**2,0))) for R in(1,1.5,2,3,5,10) if R*R>=(k*R*R/(R*R+1))**2-1e-12]
    print('k=',k,[(round(p,2),round(q,2)) for p,q in pts])
print('OK')
