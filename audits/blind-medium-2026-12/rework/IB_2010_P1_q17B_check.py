import numpy as np, sympy as sp
from scipy.integrate import solve_ivp
xi,h,l1,l2,p1,p2,rho,g,a=sp.symbols('xi h l1 l2 p1 p2 rho g a',positive=True)
# surface pressures; eliminate p2 through equilibrium; Bernoulli difference
P1=p1*(h-l1)/(h-l1-xi);P2=p2*(h-l2)/(h-l2+xi)
raw=rho*(l1+l2)*a+P1-P2+rho*g*((l1+xi)-(l2-xi))
tgt=rho*(l1+l2)*a+p1*xi/(h-l1-xi)+p2*xi/(h-l2+xi)+2*rho*g*xi
print('ODE from Bernoulli',sp.simplify((raw-tgt).subs(p2,p1+rho*g*(l1-l2)))==0)
# first integral against numerical solution of the given ODE
r,G,H,L,p,m=1.2,9.8,1.0,0.6,5.0,0.35; K=H-L
f=lambda t,y:[y[1],-(p*y[0]/(K-y[0])+p*y[0]/(K+y[0])+2*r*G*y[0])/(2*r*L)]
s=solve_ivp(f,(0,6),[m,0],rtol=1e-11,atol=1e-13,max_step=.01)
ke=r*L*s.y[1]**2; pred=p*K*np.log((K**2-s.y[0]**2)/(K**2-m**2))+r*G*(m**2-s.y[0]**2)
print('max |KE-pred|',abs(ke-pred).max(),'max KE',ke.max(),'xi range',s.y[0].min(),s.y[0].max())
