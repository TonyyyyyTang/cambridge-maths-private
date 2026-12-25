import numpy as np, sympy as sp
from scipy.integrate import quad
from scipy.special import expit
gam=lambda x,s: expit(x/s)*expit(-x/s)/s
x,s=sp.symbols('x s',positive=True)
e=sp.exp(x/s)
assert sp.simplify(sp.diff(-1/(1+e),x)-e/(s*(1+e)**2))==0
print('primitive -1/(1+e^{x/s}): ok')
f=lambda x:np.cos(x+.4)*np.exp(-x*x/9)+x
def I(F,pts,w,lo=-12,hi=12):
    P=sorted({lo,hi,*[q for p in pts for q in (p-40*w,p-5*w,p,p+5*w,p+40*w) if lo<q<hi]})
    return sum(quad(F,a,b,epsabs=1e-12,limit=200)[0] for a,b in zip(P,P[1:]))
print('mass',I(lambda x:gam(x,.01),[0],.01))
for S in (.1,.01,.001): print('s',S,'int gamma f - f(0) =',I(lambda x:gam(x,S)*f(x),[0],S)-f(0))
print('s=-0.001:',-I(lambda x:gam(x,.001)*f(x),[0],.001),' (-f(0) =',-f(0),')')
S=1e-4
for a in (2.5,-3): print('a',a,I(lambda x:gam(a*x,S)*f(x),[0],S),f(0)/abs(a))
g=lambda x:x**3-4*x+1; z=np.roots([1,0,-4,1]).real; dg=lambda x:3*x*x-4
print('delta(g):',I(lambda x:gam(g(x),S)*f(x),z,S),'sum f/|g\'| =',sum(f(z)/abs(dg(z))))
