import numpy as np, sympy as sp
from scipy.integrate import solve_ivp, quad
# units eps0=1,p=1
phiL=lambda x,y,l,a: -l/(2*np.pi)*np.log(np.hypot(x,y-a))
phi0=lambda x,y:-y/(2*np.pi*(x*x+y*y))
E0=lambda x,y:np.array([-2*x*y,x*x-y*y])/(2*np.pi*(x*x+y*y)**2)
pts=[(1.,.3),(-.7,1.1),(.4,-.9),(0,1.2)]
for d in (1e-2,1e-3,1e-4):
    print('d',d,'max |phi_d-phi_0|',max(abs(phiL(x,y,1/d,0)+phiL(x,y,-1/d,d)-phi0(x,y)) for x,y in pts))
d=1e-4; El=lambda x,y,l,a:l/(2*np.pi)*np.array([x,y-a])/(x*x+(y-a)**2)
err=max(abs(El(x,y,1/d,0)+El(x,y,-1/d,d)-E0(x,y)).max() for x,y in pts); print('Coulomb-field limit error at d=1e-4',err); assert err<1e-3
# wire field from superposing point charges; Gauss flux
x=1.3; v=quad(lambda z:x/(4*np.pi*(x*x+z*z)**1.5),-np.inf,np.inf)[0]
print('wire field',v,1/(2*np.pi*x)); assert abs(v-1/(2*np.pi*x))<1e-10
X,Y=sp.symbols('x y',real=True); P=-Y/(2*sp.pi*(X**2+Y**2))
assert sp.simplify(sp.diff(P,X,2)+sp.diff(P,Y,2))==0
assert all(sp.simplify(a)==0 for a in (-sp.diff(P,X)+2*X*Y/(2*sp.pi*(X**2+Y**2)**2),-sp.diff(P,Y)-(X**2-Y**2)/(2*sp.pi*(X**2+Y**2)**2)))
print('E=-grad phi and Laplace: ok')
s=solve_ivp(lambda t,r:E0(*r)/np.linalg.norm(E0(*r)),(0,1.2),[1.,0.],rtol=1e-10,atol=1e-12)
c=(s.y[0]**2+s.y[1]**2)/s.y[0]; print('traced field line: (x^2+y^2)/x in',c.min(),c.max(),'; starts upward:',s.y[1][-1]>0)
assert abs(c-1).max()<1e-7 and s.y[1][-1]>0
