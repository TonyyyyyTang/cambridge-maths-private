"""Independent audit checks for IB/electromagnetism/sheet-2/qx16."""
import numpy as np, sympy as sp
from scipy.integrate import solve_bvp
r,a,b,V,s=sp.symbols('r a b V sigma',positive=True)
C1,C2=sp.symbols('C1 C2')
for name,n,area,phi,R in [
 ('cylinder',1,2*sp.pi*r,V*sp.log(b/r)/sp.log(b/a),sp.log(b/a)/(2*sp.pi*s)),
 ('sphere',2,4*sp.pi*r**2,V*a*(b-r)/(r*(b-a)),(b-a)/(4*sp.pi*s*a*b))]:
    assert sp.simplify(sp.diff(r**n*sp.diff(phi,r),r))==0
    assert sp.simplify(phi.subs(r,a)-V)==0 and sp.simplify(phi.subs(r,b))==0
    I=sp.simplify(-s*sp.diff(phi,r)*area)
    assert sp.diff(I,r)==0 and sp.simplify(sp.expand_log(V/I-R,force=True))==0
    # series resistance of thin shells: R = int dr/(sigma*area)
    assert sp.simplify(sp.expand_log(sp.integrate(1/(s*area),(r,a,b))-R,force=True))==0
    # heat balance: int J.E dvol = V^2/R
    P=sp.integrate(sp.expand(s*sp.diff(phi,r)**2*area),(r,a,b))
    assert sp.simplify(sp.expand_log(P-V**2/R,force=True))==0
    # numerical BVP, a=1,b=3,V=2,sigma=5
    x=np.linspace(1,3,50)
    q=solve_bvp(lambda x,y:np.vstack([y[1],-n*y[1]/x]),lambda l,h:np.array([l[0]-2,h[0]]),x,np.zeros((2,50)),tol=1e-9)
    f=sp.lambdify(r,phi.subs({a:1,b:3,V:2}))
    err=np.max(np.abs(q.y[0]-f(q.x))); assert err<1e-6
    print(name,'I =',I,' R ok; shell sum ok; heat ok; BVP err %.1e'%err)
# thin-gap limit: both reduce to d/(sigma*area)
d=sp.symbols('d',positive=True)
print(sp.limit(sp.log((a+d)/a)/(2*sp.pi*s)/(d/(s*2*sp.pi*a)),d,0), sp.limit(d/(4*sp.pi*s*a*(a+d))/(d/(s*4*sp.pi*a**2)),d,0))
print('ALL PASS')
