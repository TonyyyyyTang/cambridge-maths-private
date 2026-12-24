import numpy as np
from scipy.special import j0,j1,jn_zeros
from scipy.integrate import quad,solve_ivp
from scipy.optimize import brentq
dj=lambda z:-j1(z)
for a,b in [(1.3,2.7),(4.,.5),(6.1,6.0)]:
    I=quad(lambda x:j0(a*x)*j0(b*x)*x,0,1,epsabs=1e-13)[0]
    C=(b*j0(a)*dj(b)-a*j0(b)*dj(a))/(a*a-b*b); print(a,b,I,C); assert abs(I-C)<1e-11
# eigenvalues by shooting on the ODE itself (series start), without Bessel functions
def u1(l):
    e=1e-3
    s=solve_ivp(lambda x,Y:[Y[1],-Y[1]/x-l*Y[0]],(e,1),[1-l*e*e/4,-l*e/2],rtol=1e-10,atol=1e-12); return s.y[0,-1]
assert min(u1(l) for l in np.linspace(-60,0,13))>0.99   # no non-positive eigenvalues
g=np.linspace(.1,160,60); v=[u1(l) for l in g]
ev=[brentq(u1,g[i],g[i+1],xtol=1e-9) for i in range(59) if v[i]*v[i+1]<0]
print(ev,jn_zeros(0,4)**2); assert len(ev)==4 and np.allclose(ev,jn_zeros(0,4)**2,rtol=1e-6)
# orthogonality under a Robin condition A u + B u' = 0 at 1 with A=1,B=2
f=lambda k:j0(k)+2*k*dj(k); g=np.linspace(.1,12,300)
ks=[brentq(f,g[i],g[i+1]) for i in range(299) if f(g[i])*f(g[i+1])<0]
for i in range(len(ks)):
    for m in range(i): assert abs(quad(lambda x:x*j0(ks[i]*x)*j0(ks[m]*x),0,1)[0])<1e-10
# different conditions for the two functions: not orthogonal
print("mixed conditions",quad(lambda x:x*j0(ks[0]*x)*j0(jn_zeros(0,1)[0]*x),0,1)[0])
print("all checks passed")
