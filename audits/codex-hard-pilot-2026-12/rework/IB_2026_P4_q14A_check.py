import sympy as sp, numpy as np
from scipy.integrate import solve_ivp
x,y,c=sp.symbols('x y c'); F=sp.Function('F'); a=2*x*y; b=x**2-y**2; H=x*y**2-x**3/3
print("div",sp.diff(a,x)+sp.diff(b,y)); assert sp.expand(sp.diff(H,y)-a)==0 and sp.expand(-sp.diff(H,x)-b)==0
u=F(H); assert sp.simplify((a*sp.diff(u,x)+b*sp.diff(u,y)).doit())==0
assert sp.expand(3*H-sp.im(sp.expand((sp.Symbol('Y',real=True)+sp.I*sp.Symbol('X',real=True))**3)).subs({sp.Symbol('X',real=True):x,sp.Symbol('Y',real=True):y}))==0
assert sp.factor(3*H)-x*(3*y**2-x**2)==0 or sp.expand(3*H-x*(3*y**2-x**2))==0
h=sp.lambdify((x,y),H)
for s in [(1,.2),(1,1.),(-1,.3),(-1,2),(.3,2),(.5,-1.5)]:
    for sg in (1,-1):
        S=solve_ivp(lambda t,v:[sg*2*v[0]*v[1],sg*(v[0]**2-v[1]**2)],(0,.4),s,rtol=1e-11,atol=1e-12)
        w=h(S.y[0],S.y[1]); assert abs(w-w[0]).max()<1e-7*max(1,abs(S.y).max()**3)
        k=lambda X,Y:np.floor((np.degrees(np.arctan2(Y,X))-30)/60)%6
        assert len(set(k(S.y[0],S.y[1])))==1
print("H conserved; orbits stay in their 60-degree sector")
# direction along the rays
for d in (90,30,-30,-90,-150,150):
    X,Y=np.cos(np.radians(d)),np.sin(np.radians(d)); A,B=2*X*Y,X*X-Y*Y; print(d,"radial",round(A*X+B*Y,6),"cross",round(abs(A*Y-B*X),9))
# vertices: x-axis tangent vertical, y=+-x tangent horizontal
print("branch y^2 =",sp.solve(sp.Eq(H,c),y))
