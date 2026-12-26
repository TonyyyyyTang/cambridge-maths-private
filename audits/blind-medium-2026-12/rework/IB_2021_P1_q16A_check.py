import numpy as np, sympy as sp
from scipy.integrate import solve_ivp
x,y,t,e=sp.symbols('x y t epsilon',real=True)
phi=e*y*sp.sin(x-t);u,v=phi.diff(x),phi.diff(y)
av=lambda f:sp.simplify(sp.integrate(sp.expand(sp.expand_trig(f)),(t,0,2*sp.pi))/(2*sp.pi))
D=lambda f:f.diff(t)+u*f.diff(x)+v*f.diff(y)
print('u',u,v,'div',sp.simplify(u.diff(x)+v.diff(y)))
print('acc ok',sp.simplify(D(u)-(e*y*sp.sin(x-t)+e**2*(1-y**2)*sp.sin(x-t)*sp.cos(x-t)))==0,sp.simplify(D(v)-(-e*sp.cos(x-t)+e**2*y*sp.cos(x-t)**2))==0)
print('averages',av(u),av(v),av(D(u)),av(D(v)))
T=np.linspace(0,2*np.pi,400)
for E in(.1,.05,.025):
    s=solve_ivp(lambda t,p:[E*p[1]*np.cos(p[0]-t),E*np.sin(p[0]-t)],(0,2*np.pi),[0,0],t_eval=T,rtol=1e-12,atol=1e-15)
    X=E**2*(np.sin(2*T)/4+T/2-np.sin(T));Y=E*(np.cos(T)-1)
    print(E,'err x/e^4',abs(s.y[0]-X).max()/E**4,'err y/e^3',abs(s.y[1]-Y).max()/E**3,'mean vel/e^2',s.y[:,-1]/(2*np.pi)/E**2)
