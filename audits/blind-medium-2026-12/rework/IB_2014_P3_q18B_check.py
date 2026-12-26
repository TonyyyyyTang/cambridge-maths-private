"""Bubble: PDE residuals symbolically, then direct time integration of the bubble ODE with p0 = 14 p_inf/3."""
import sympy as sp, numpy as np
from scipy.integrate import solve_ivp
from scipy.optimize import brentq
r,t,rho,pinf=sp.symbols('r t rho p_inf',positive=True); R=sp.Function('R')(t)
u=R**2*R.diff(t)/r**2
p=pinf-rho*u**2/2+rho/r*sp.diff(R**2*R.diff(t),t)
assert sp.simplify(sp.diff(r**2*u,r))==0 and sp.simplify(u.subs(r,R)-R.diff(t))==0
assert sp.simplify(u.diff(t)+u*u.diff(r)+p.diff(r)/rho)==0     # Euler, not Bernoulli
ex=sp.simplify(p.subs(r,R)-pinf-rho/2*(3*R.diff(t)**2+2*R*R.diff(t,2)))
assert ex==0; print("Euler equation, continuity, interface condition and p_s formula: residuals 0")
def turn(P):  # rho=p_inf=a=1, first max of R
    f=lambda t,y:[y[1],((P*y[0]**-4-1)-1.5*y[1]**2)/y[0]]
    ev=lambda t,y:y[1] if t>1e-3 else 1.0
    ev.terminal=True;ev.direction=-1
    s=solve_ivp(f,(0,50),[1,0],events=ev,rtol=1e-11,atol=1e-13,max_step=0.01)
    return s.y[0,-1],s.t[-1],s.y[1,:-1].min()
print("p0=14/3: R_max, time, min Rdot before =",turn(14/3)); assert abs(turn(14/3)[0]-2)<1e-6
P=brentq(lambda P:turn(P)[0]-2,3,7,xtol=1e-9); print("p0/p_inf found by shooting for R_max=2a:",P," 14/3 =",14/3); assert abs(P-14/3)<1e-6
