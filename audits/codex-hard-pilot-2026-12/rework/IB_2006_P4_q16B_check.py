import sympy as sp, numpy as np
from scipy import optimize
th,c,g=sp.symbols('theta c g',positive=True)
x=c*(th-sp.sin(th));y=-c*(1-sp.cos(th));yp=sp.diff(y,th)/sp.diff(x,th)
Y,P=sp.symbols('Y P');F=sp.sqrt(1+P**2)/sp.sqrt(-2*g*Y)
sub=lambda e:e.subs({Y:y,P:yp})
FP=sub(sp.diff(F,P))
EL=sp.diff(FP,th)/sp.diff(x,th)-sub(sp.diff(F,Y)); FI=sub(F-P*sp.diff(F,P))
for t in(.4,1.3,2.2,3.0):
    v={th:t,c:.7,g:9.81}
    assert abs(sp.N(EL.subs(v)))<1e-10 and abs(sp.N(FI.subs(v))-1/np.sqrt(4*9.81*.7))<1e-10
assert abs(sp.N(FP.subs({th:sp.pi,c:.7,g:9.81})))<1e-12
print('Euler-Lagrange, first integral, natural condition ok')
# independent discrete minimisation of T: polygonal wire, exact time on each straight segment
G=9.81;x0=2.;M=60
xs=x0*np.linspace(0,1,M+1)**2
def T(d): # d=-y at nodes 1..M ; v=sqrt(2 g d); segment time = length/mean speed
    d=np.concatenate([[0],np.abs(d)]);v=np.sqrt(2*G*d)
    return (2*np.hypot(np.diff(xs),np.diff(d))/(v[1:]+v[:-1])).sum()
r=optimize.minimize(T,np.sqrt(xs[1:]),method='L-BFGS-B',options=dict(maxiter=20000,maxfun=10**6,ftol=1e-15,gtol=1e-10))
print('min T',r.fun,'exact',np.sqrt(np.pi*x0/G),' y(x0)',-abs(r.x[-1]),'exact',-2*x0/np.pi)
assert abs(r.fun-np.sqrt(np.pi*x0/G))<2e-3 and abs(abs(r.x[-1])-2*x0/np.pi)<1e-2
cc=x0/np.pi;t=np.array([optimize.brentq(lambda t:cc*(t-np.sin(t))-q,0,np.pi+1e-9) for q in xs[1:]])
e=abs(abs(r.x)-cc*(1-np.cos(t))).max();print('max shape error',e);assert e<2e-2
# brachistochrones to other end heights are slower: T=sqrt(c/g)*Theta, c=x0/(Theta-sin Theta)
Th=np.linspace(.2,6.2,2001);TT=Th*np.sqrt(x0/(Th-np.sin(Th))/G);print('best Theta',Th[TT.argmin()]);assert abs(Th[TT.argmin()]-np.pi)<.01
