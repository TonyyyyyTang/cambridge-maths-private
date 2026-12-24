"""Independent audit checks for IB/electromagnetism/sheet-2/qx19."""
import numpy as np, sympy as sp
from scipy.integrate import quad, dblquad
# 1. Direct Biot-Savart (mu0=J=1), infinite cylinder; z' integrated analytically.
a=1.3
def Bz(rho): return quad(lambda p:(a*a-a*rho*np.cos(p))/(a*a+rho*rho-2*a*rho*np.cos(p)),0,2*np.pi,limit=400)[0]/(2*np.pi)
for rho,e in [(0,1),(.4,1),(1.0,1),(1.25,1),(1.35,0),(2,0),(7,0)]:
    v=Bz(rho); assert abs(v-e)<1e-7; print('Biot-Savart Bz(%.2f)=%.9f expected %d'%(rho,v,e))
# 2. Long but finite cylinder: in-plane component vanishes at mid-plane, Bz approaches the limit.
for L in (10,40,160):
    g=lambda p,rho:(a*a-a*rho*np.cos(p))
    def F(rho):
        def h(p):
            D=a*a+rho*rho-2*a*rho*np.cos(p); return g(p,rho)*2*L/(D*np.sqrt(D+L*L))
        return quad(h,0,2*np.pi,limit=400)[0]/(4*np.pi)
    print('half-length',L,'Bz(0.5)=%.6f Bz(3)=%.6f'%(F(.5),F(3.)))
assert abs(F(.5)-1)<1e-4 and abs(F(3.))<1e-4
# 3. Field off the element itself: Bz ON the surface = mean of the two sides.
v=quad(lambda p:(a*a-a*a*np.cos(p))/(2*a*a*(1-np.cos(p))),1e-6,2*np.pi-1e-6)[0]/(2*np.pi)
print('surface value %.6f (mean = 1/2)'%v); assert abs(v-.5)<1e-5
# 4. Finite-thickness shell: any profile gives (B_in^2-B_out^2)/(2 mu0), thickness -> 0.
x,mu,J,d,A=sp.symbols('x mu0 J d A',positive=True)
for w in (sp.Integer(1),2*x/d,6*x*(d-x)/d**2):
    j=J*w/d; assert sp.simplify(sp.integrate(j,(x,0,d))-J)==0
    B=mu*J-mu*sp.integrate(j.subs(x,sp.Symbol('t')),(sp.Symbol('t'),0,x))
    f=sp.limit(sp.integrate(sp.expand(j*B*(A+x)/A),(x,0,d)),d,0)
    assert sp.simplify(f-mu*J**2/2)==0
print('shell profiles: force/area = mu0 J^2/2')
# 5. vector identities
n=sp.Matrix([1,0,0]);K=sp.Matrix([0,J,0]);Bi=sp.Matrix([0,0,mu*J])
assert n.cross(-Bi)==mu*K and K.cross(Bi/2)==sp.Matrix([mu*J**2/2,0,0])
print('ALL PASS')
