"""Eulerian averages from phi; dyed particle by direct ODE integration with error scaling."""
import sympy as sp, numpy as np
from scipy.integrate import solve_ivp
x,y,t,e=sp.symbols('x y t epsilon',real=True); phi=e*y*sp.cos(x-t)
u,v=sp.diff(phi,x),sp.diff(phi,y); av=lambda f:sp.simplify(sp.integrate(sp.expand(sp.expand_trig(f)),(t,0,2*sp.pi))/(2*sp.pi))
D=lambda f:sp.diff(f,t)+u*sp.diff(f,x)+v*sp.diff(f,y)
print("u =",(u,v)," div u =",sp.simplify(sp.diff(u,x)+sp.diff(v,y)))
assert sp.simplify(sp.diff(u,x)+sp.diff(v,y)+e*y*sp.cos(x-t))==0
assert av(u)==0 and av(v)==0
ax,ay=D(u),D(v)
assert sp.simplify(ax-(e*y*sp.cos(x-t)+e**2*(y**2-1)*sp.sin(x-t)*sp.cos(x-t)))==0
assert sp.simplify(ay-(e*sp.sin(x-t)+e**2*y*sp.sin(x-t)**2))==0
print("mean velocity",(av(u),av(v)),"mean acceleration",(av(ax),av(ay))); assert av(ax)==0 and sp.simplify(av(ay)-e**2*y/2)==0
prev=None
for E in (.1,.05,.025):
    T=np.linspace(0,2*np.pi,400)
    s=solve_ivp(lambda s,q:[-E*q[1]*np.sin(q[0]-s),E*np.cos(q[0]-s)],(0,2*np.pi),[0,0],t_eval=T,rtol=1e-12,atol=1e-14).y
    er=(abs(s[0]-E**2*(T/2-np.sin(2*T)/4)).max(),abs(s[1]-E*np.sin(T)).max()); drift=s[:,-1]/(2*np.pi)
    print(f"eps={E}: max errors x,y = {er[0]:.3e},{er[1]:.3e}; mean velocity/eps^2 = {drift/E**2}")
    if prev: assert 12<prev[0]/er[0]<20 and 6<prev[1]/er[1]<10   # eps^4 and eps^3
    prev=er
assert abs(drift[0]/E**2-.5)<.01
