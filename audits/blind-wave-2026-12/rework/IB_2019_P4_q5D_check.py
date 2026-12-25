import sympy as sp
from mpmath import mp, quad, linspace, exp, sin, cos, pi, inf, mpf
x=sp.symbols('x',real=True);e=sp.symbols('e',positive=True)
g=-2*e*x/(sp.pi*(e**2+x**2)**2)
assert sp.simplify(sp.diff(e/(sp.pi*(e**2+x**2)),x)-g)==0
assert sp.integrate(x**2/(1+x**2)**2,(x,-sp.oo,sp.oo))==sp.pi/2
mp.dps=20
phi=lambda x:exp(-x*x)*(2+3*sin(x)+x*x)   # phi'(0)=3
for ep in ['0.1','0.01','0.001','0.0001']:
    ep=mpf(ep); pts=[-inf,-10,-1,-30*ep,-3*ep,0,3*ep,30*ep,1,10,inf]
    pts=sorted(set(pts))
    val=quad(lambda u:phi(u)*(-2*ep*u)/(pi*(ep**2+u**2)**2),pts); print(ep,mp.nstr(val,10),'target -phi\'(0) = -3')
assert abs(val+3)<2e-3
