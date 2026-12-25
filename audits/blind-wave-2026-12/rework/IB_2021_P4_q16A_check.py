"""Integrate the equation from (b) directly and compare with (c), (d); check Euler and mass."""
import numpy as np, sympy as sp
from scipy.integrate import solve_ivp, quad
# symbolic: velocity Q/(4 pi r^2), pressure from Bernoulli satisfy continuity and Euler
r,t,rho,p0=sp.symbols('r t rho p0',positive=True); Q=sp.Function('Q')(t)
u=Q/(4*sp.pi*r**2)
p=p0+rho*(Q.diff(t)/(4*sp.pi*r)-u**2/2)
assert sp.simplify(sp.diff(r**2*u,r))==0
assert sp.simplify(u.diff(t)+u*u.diff(r)+p.diff(r)/rho)==0
assert sp.limit(p.subs(Q.diff(t),3).subs(Q,2),r,sp.oo)==p0
print("continuity, radial Euler, far pressure: OK")
# numeric: a a'' + 3/2 a'^2 = -P with P=p0/rho, from rest
P,a0=1.7,0.8
def rhs(t,y): return [y[1],(-P-1.5*y[1]**2)/y[0]]
ev=lambda t,y:y[0]-0.01*a0
ev.terminal=True
s=solve_ivp(rhs,[0,5],[a0,0],rtol=1e-11,atol=1e-13,events=ev,method='DOP853')
a,v=s.y; k=a<0.999*a0
pred=-np.sqrt(2*P/3*(a0**3/a**3-1))
err=np.max(np.abs(v[k]/pred[k]-1)); print("max rel error of adot(a):",err); assert err<1e-6
# x^3 = sin^2 th : integral_0^1 x^{3/2}(1-x^3)^{-1/2}dx = (2/3) int sin^{2/3} th dth
I=2/3*quad(lambda th:np.sin(th)**(2/3),0,np.pi/2)[0]
tau=a0*np.sqrt(3/(2*P))*I
rest=np.sqrt(3/(2*P))*quad(lambda x:(a0**3/x**3-1)**-.5,0,0.01*a0)[0]
print("tau integral",tau,"ODE",s.t[-1]+rest,"coefficient",np.sqrt(1.5)*I); assert abs(tau-s.t[-1]-rest)<1e-7
print("ALL OK")
