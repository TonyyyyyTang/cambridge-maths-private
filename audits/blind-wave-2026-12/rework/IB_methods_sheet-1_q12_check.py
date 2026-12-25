from sympy import *
import numpy as np
from scipy.linalg import eigh
x,e=symbols('x e')
y=x*(1-x); R=integrate(diff(y,x)**2,(x,0,1))/integrate(y**2,(x,0,1)); print("R[x(1-x)] =",R); assert R==10
Y=Function('Y')(x); c=pi*cot(pi*x)
assert simplify((diff(Y,x)**2-pi**2*Y**2-(diff(Y,x)-c*Y)**2-diff(c*Y**2,x)).rewrite(tan).doit().subs(tan(pi*x),Symbol('T')).expand())==0; print("identity y'^2-pi^2y^2=(y'-pi cot y)^2+(pi cot y^2)': ok")
# (b): F'(0) formula, for a non-minimiser, against direct derivative
p,q,w=1+x,x**2,1+x**2; y0,eta=x*(1-x),x**2*(1-x)
Nn=lambda u:integrate(expand(p*diff(u,x)**2+q*u**2),(x,0,1)); D=lambda u:integrate(expand(w*u**2),(x,0,1))
Rq=Nn(y0)/D(y0); F1=diff(Nn(y0+e*eta)/D(y0+e*eta),e).subs(e,0)
f=-diff(p*diff(y0,x),x)+q*y0-Rq*w*y0
assert simplify(F1-2*integrate(expand(f*eta),(x,0,1))/D(y0))==0; print("F'(0)=(2/D) int (wLy-R wy) eta: ok")
# variational minima vs finite-difference eigenvalues for that p,q,w
n=1500;h=1/n;s=np.linspace(0,1,n+1)[1:-1];P=lambda t:1+t
K=np.diag((P(s-h/2)+P(s+h/2))/h**2+s**2)-np.diag(P(s[:-1]+h/2)/h**2,1)-np.diag(P(s[:-1]+h/2)/h**2,-1)
ev=eigh(K,np.diag(1+s**2),subset_by_index=[0,1],eigvals_only=True)
t,wt=np.polynomial.legendre.leggauss(60);t=(t+1)/2;wt=wt/2
B=[np.polynomial.Polynomial([0,1,-1])*np.polynomial.Polynomial([0]*k+[1]) for k in range(9)]
v=np.array([b(t) for b in B]);d=np.array([b.deriv()(t) for b in B])
Kr=(d*wt*(1+t))@d.T+(v*wt*t**2)@v.T;Mr=(v*wt*(1+t**2))@v.T
m,c1=eigh(Kr,Mr); 
# minimise R over the M-orthogonal complement of y1
import scipy.linalg as sl
Z=sl.null_space((Mr@c1[:,0])[None,:]); m2=eigh(Z.T@Kr@Z,Z.T@Mr@Z,eigvals_only=True)[0]
print("eigenvalues of L (FD):",ev,"; min R:",m[0],"; min R on y1-perp:",m2); assert abs(ev[0]-m[0])<1e-3*m[0] and abs(ev[1]-m2)<1e-3*m2
