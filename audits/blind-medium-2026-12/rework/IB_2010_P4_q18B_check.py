import sympy as sp, numpy as np
from scipy.integrate import quad
r,a,d,m=sp.symbols('r a d m',positive=True); th=sp.Symbol('theta',real=True)
s=lambda b,M:M/(4*sp.pi)*sp.log(r**2+b**2-2*r*b*sp.cos(th))
p1=s(d,m); R2=r**2+d**2-2*r*d*sp.cos(th)
assert sp.simplify(sp.diff(p1,r)-m*(r-d*sp.cos(th))/(2*sp.pi*R2))==0 and sp.simplify(sp.diff(p1,th)/r-m*d*sp.sin(th)/(2*sp.pi*R2))==0
phi=p1+s(a**2/d,m)-m/(2*sp.pi)*sp.log(r)
assert sp.simplify(sp.diff(r*sp.diff(phi,r),r)/r+sp.diff(phi,th,2)/r**2)==0
assert sp.simplify(sp.diff(phi,r).subs(r,a))==0
ut=sp.simplify((sp.diff(phi,th)/r).subs(r,a)); assert sp.simplify(ut-m*d*sp.sin(th)/(sp.pi*(a**2+d**2-2*a*d*sp.cos(th))))==0
print('harmonic, u_r(a)=0, u_theta(a) ok')
for A,D in((1,1.3),(1,2),(.5,4)):   # m=rho=1
    I=quad(lambda q:A*D*D*np.sin(q)**2*np.cos(q)/(A*A+D*D-2*A*D*np.cos(q))**2,0,2*np.pi,limit=400)[0]; F=I/(2*np.pi**2)
    dw=lambda z:(1/(z-D)+1/(z-A*A/D)-1/z)/(2*np.pi)
    q=np.arange(4000)*2*np.pi/4000; rr=(A+D)/2; z=rr*np.exp(1j*q)   # Blasius on a circle between cylinder and source
    B=.5j*np.sum(dw(z)**2*1j*z)*2*np.pi/4000
    ex=A*A/(2*np.pi*D*(D*D-A*A)); print(A,D,'F integral',F,'Blasius Fx-iFy',B,'closed form',ex)
    assert F>0 and abs(F-ex)<1e-9 and abs(B-ex)<1e-9
print('ALL PASSED')
