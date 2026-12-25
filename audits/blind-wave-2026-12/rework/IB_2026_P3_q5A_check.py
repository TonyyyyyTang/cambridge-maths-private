import sympy as sp, numpy as np
from scipy.integrate import quad
g=lambda x,s:np.exp(-x*x/2/s/s)/np.sqrt(2*np.pi)/s
for s in (.6,1.,2.3):
  for k in (-1.7,0,.4,2.):
    re=quad(lambda x:g(x,s)*np.cos(k*x),-12*s,12*s,epsabs=1e-12)[0]; im=quad(lambda x:-g(x,s)*np.sin(k*x),-12*s,12*s,epsabs=1e-12)[0]
    assert abs(re+1j*im-np.exp(-s*s*k*k/2))<1e-9
print("transform = exp(-sigma^2 k^2/2): ok")
for a,b in ((.6,1.1),(2.,.5),(1.,1.)):
  for x in (-2.,0.,.7,3.):
    c=quad(lambda y:g(y,a)*g(x-y,b),-30,30,points=[0,x],epsabs=1e-12,limit=200)[0]
    assert abs(c-g(x,np.hypot(a,b)))<1e-9
print("convolution = g_{sigma3}: ok")
k,s=sp.symbols('k s',positive=True); G=sp.exp(-s**2*k**2/2); assert sp.simplify(sp.diff(G,k)+s**2*k*G)==0 and G.subs(k,0)==1
print("ODE and initial value: ok\nALL PASS")
