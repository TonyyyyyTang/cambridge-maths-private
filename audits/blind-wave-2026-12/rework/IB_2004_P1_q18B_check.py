import sympy as sp, numpy as np
from scipy.integrate import cumulative_simpson, simpson
H,V,A,e=sp.symbols('H V A epsilon0',positive=True); a,z,c1,c2,d1,d2=sp.symbols('a z c1 c2 d1 d2',real=True)
f,g=c1*z+c2,d1*z+d2
s=sp.solve([f.subs(z,-H),f.subs(z,a)-V,g.subs(z,H),g.subs(z,a)-V],[c1,c2,d1,d2],dict=True)[0]
E1,E2=-s[c1],-s[d1]
W2=e*A/2*(E1**2*(a+H)+E2**2*(H-a))
sig=[e*E1,e*(E2-E1),-e*E2]; W1=sp.Rational(1,2)*A*sum(q*p for q,p in zip(sig,[0,V,0]))
cl=e*A*V**2*H/(H**2-a**2)
print('surface charges',[sp.factor(q) for q in sig],'sum',sp.simplify(sum(sig)))
print('(2)=claim',sp.simplify(W2-cl)==0,'(1)=claim',sp.simplify(W1-cl)==0)
print('dW/da',sp.factor(cl.diff(a)),' W(0)',cl.subs(a,0),' W-W(0)',sp.factor(cl-cl.subs(a,0)))
# general identity (1)=(2) for a smooth charge, phi=0 on the boundary (1D, eps0=1)
y=np.linspace(-1,1,20001); r=np.exp(-40*(y-.3)**2)*(1+np.sin(5*y))
I=cumulative_simpson(r,x=y,initial=0); J=cumulative_simpson(I,x=y,initial=0); k=J[-1]/2
print('smooth charge: (1)',.5*simpson(r*(k*(y+1)-J),x=y),'(2)',.5*simpson((I-k)**2,x=y))
# numerical plates smeared over width w: energy tends to the closed form
H0,a0=1.,.35
for w in (.05,.01,.002):
    y=np.linspace(-H0,H0,400001); r=np.exp(-((y-a0)/w)**2/2); I=cumulative_simpson(r,x=y,initial=0);J=cumulative_simpson(I,x=y,initial=0)
    ph=J[-1]/(2*H0)*(y+H0)-J; m=np.interp(a0,y,ph); print('smeared plate w',w,'W',.5*simpson(r*ph,x=y)/m**2,'closed form',H0/(H0**2-a0**2))
