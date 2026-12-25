import sympy as sp, numpy as np
from scipy.integrate import quad
from scipy.optimize import brentq
x,k,e=sp.symbols('x k e',positive=True)
eta=sp.Function('eta')(x)
Y=k*sp.cosh(x/k)
# Euler-Lagrange for f=2*pi*y*sqrt(1+y'^2)
y,p=sp.symbols('y p'); f=2*sp.pi*y*sp.sqrt(1+p**2)
s={y:Y,p:sp.diff(Y,x)}
EL=f.diff(y).subs(s)-sp.diff(f.diff(p).subs(s),x)
print('EL residual max',max(abs(sp.N(EL.subs({k:kk,x:xx}))) for kk in(0.5,1.3) for xx in(0.2,0.9)))
# number of k for r/l
s0=brentq(lambda s:s*np.tanh(s)-1,.5,3); m=np.cosh(s0)/s0
print('s0,min r/l',s0,m)
g=lambda s:np.cosh(s)/s
S=np.linspace(1e-3,40,400001)
for R in(m*.999,m*1.001,2,5): print('r/l=%.4f roots:'%R,int(np.sum(np.diff(np.sign(g(S)-R))!=0)))
# second variation vs direct finite differences of the exact area
L=1.0
for K in(0.4,0.9,1.7):
    n=lambda t:(1-t*t)*(1+.3*t+.5*t*t); dn=lambda t:-2*t*(1+.3*t+.5*t*t)+(1-t*t)*(.3+t)
    A=lambda q:quad(lambda t:2*np.pi*(K*np.cosh(t/K)+q*n(t))*np.sqrt(1+(np.sinh(t/K)+q*dn(t))**2),-L,L,epsabs=1e-12,epsrel=1e-12,limit=200)[0]
    h=2e-3; num=(A(h)-2*A(0)+A(-h))/h**2/2; fst=(A(h)-A(-h))/(2*h)
    form=np.pi*quad(lambda t:(K*dn(t)**2-n(t)**2/K)/np.cosh(t/K)**2,-L,L)[0]
    print('k=%.1f first var %.1e; eps^2 coeff %.6f; formula %.6f'%(K,fst,num,form)); assert abs(num-form)<1e-3*max(1,abs(form))
