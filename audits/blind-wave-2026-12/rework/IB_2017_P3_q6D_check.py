import numpy as np, sympy as sp
from scipy.optimize import minimize_scalar
x,y,l=sp.symbols('x y l',real=True)
sol=sp.solve([y-2*l*x,x-2*l*y,x*x+y*y-1],[x,y,l],dict=True)
for s in sol: print(s,"z =",(x*y).subs(s))
assert len(sol)==4 and {(x*y).subs(s) for s in sol}=={sp.Rational(1,2),-sp.Rational(1,2)}
t=np.linspace(0,2*np.pi,400001); z=np.cos(t)*np.sin(t); assert abs(z.max()-.5)<1e-9 and abs(z.min()+.5)<1e-9
for V in (1.,7.3,100.):
    # volume and cap area by quadrature-free definition: V = pi r^2 h + 2/3 pi r^3
    h=lambda r:(V-2*np.pi*r**3/3)/(np.pi*r*r)
    C=lambda r:2*np.pi*r*h(r)+2*2*np.pi*r*r
    rmax=(3*V/2/np.pi)**(1/3)
    m=minimize_scalar(C,bounds=(1e-3*rmax,rmax),method='bounded',options=dict(xatol=1e-11))
    r0=(3*V/8/np.pi)**(1/3); print(V,m.x,r0,h(m.x),2*r0,m.fun,8*np.pi*r0**2,"C(rmax)=",C(rmax))
    assert abs(m.x-r0)<1e-5 and abs(h(m.x)-2*r0)<1e-4 and m.fun<C(rmax) and abs(m.fun-8*np.pi*r0**2)<1e-8*m.fun
print("ALL OK")
