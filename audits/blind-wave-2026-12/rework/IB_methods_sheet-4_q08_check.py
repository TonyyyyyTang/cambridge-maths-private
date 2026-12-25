import sympy as sp, numpy as np
from scipy.integrate import quad
x,xi=sp.symbols('x xi',real=True); y,eta=sp.symbols('y eta',positive=True)
G=sp.log(((x-xi)**2+(y-eta)**2)/((x-xi)**2+(y+eta)**2))/(4*sp.pi)
assert sp.simplify(sp.diff(G,xi,2)+sp.diff(G,eta,2))==0 and G.subs(eta,0)==0
K=y/(sp.pi*((x-xi)**2+y**2))
assert sp.simplify(-sp.diff(G,eta).subs(eta,0)-K)==0
assert sp.simplify(sp.diff(K,x,2)+sp.diff(K,y,2))==0
# unit delta: flux of grad G round a small circle about (x,y)=(0.3,0.7)
gx=sp.lambdify((xi,eta),sp.diff(G,xi).subs({x:.3,y:.7})); gy=sp.lambdify((xi,eta),sp.diff(G,eta).subs({x:.3,y:.7}))
fl=quad(lambda t:.2*(gx(.3+.2*np.cos(t),.7+.2*np.sin(t))*np.cos(t)+gy(.3+.2*np.cos(t),.7+.2*np.sin(t))*np.sin(t)),0,2*np.pi)[0]
print("flux of grad G about source:",fl); assert abs(fl-1)<1e-8
print("Green function, boundary kernel, harmonicity OK")
a=1.3
P=lambda X,Y,X0:Y/np.pi/((X-X0)**2+Y**2)
cl=lambda X,Y:(np.arctan((X+a)/Y)-np.arctan((X-a)/Y))/np.pi
for X in (-3,-1.3,0,.4,1.3,2.5):
    for Y in (.1,.7,3):
        q=quad(lambda s:P(X,Y,s),-a,a,points=[X] if abs(X)<a else None)[0]
        # inverse transform of exp(-|k|y) * 2 sin(ka)/k
        ft=quad(lambda k:2*a*np.sinc(k*a/np.pi)*np.exp(-k*Y)*np.cos(k*X),0,40/Y,limit=2000)[0]/np.pi
        assert abs(q-cl(X,Y))<1e-9 and abs(ft-cl(X,Y))<1e-8
    assert abs(cl(a,.7)-np.arctan(2*a/.7)/np.pi)<1e-12
print("part iv: Poisson integral = Fourier inversion = arctan form; edge value OK")
print("edge y->0:",cl(a,1e-9)); assert abs(cl(a,1e-9)-.5)<1e-8
print("constant data:",quad(lambda s:P(.2,.7,s),-np.inf,np.inf)[0]); assert abs(quad(lambda s:P(.2,.7,s),-np.inf,np.inf)[0]-1)<1e-9
for Y in (.1,.5,1,2): print("y/a=%.1f"%Y,["%.3f"%((np.arctan((X+1)/Y)-np.arctan((X-1)/Y))/np.pi) for X in (0,.5,1,1.5,2,3)])
print("ALL PASS")
