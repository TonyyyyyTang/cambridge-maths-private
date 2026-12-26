from sympy import *
import numpy as np
from scipy.linalg import eigh
x=symbols('x',positive=True); n=symbols('n',positive=True,integer=True); lam=symbols('lam')
f=Function('f')(x)
assert simplify(-diff(x**3*diff(f,x),x)-x*f-lam*x*f + x**2*(x*diff(f,x,2)+3*diff(f,x)+(1+lam)/x*f))==0
y=sin(n*pi*log(x))/x
assert simplify(x*diff(y,x,2)+3*diff(y,x)+(1+n**2*pi**2)/x*y)==0
assert y.subs(x,1)==0 and simplify(y.subs(x,E))==0
from mpmath import quad,e,sin as s,log as lg,pi as p
for a in range(1,5):
    for b in range(1,5):
        I=quad(lambda t:t*(s(a*p*lg(t))/t)*(s(b*p*lg(t))/t),[1,1.5,2,2.4,e]); assert abs(I-(0.5 if a==b else 0))<1e-10
# spectrum from a linear finite-element discretisation of the weak form on [1,e]: no missed eigenvalue
N=1500; X=np.linspace(1,np.e,N+1); h=X[1]-X[0]
K=np.zeros((N+1,N+1)); M=np.zeros((N+1,N+1)); g=np.array([-1,1])/np.sqrt(3)
for i in range(N):
    for q in g:
        t=X[i]+h*(1+q)/2; ph=np.array([(1-q)/2,(1+q)/2]); dp=np.array([-1,1])/h; w=h/2
        K[i:i+2,i:i+2]+=w*(t**3*np.outer(dp,dp)-t*np.outer(ph,ph)); M[i:i+2,i:i+2]+=w*t*np.outer(ph,ph)
ev=eigh(K[1:-1,1:-1],M[1:-1,1:-1],eigvals_only=True,subset_by_index=[0,4])
print("FEM eigenvalues/pi^2",ev/np.pi**2); assert np.allclose(ev/np.pi**2,[1,4,9,16,25],rtol=1e-3)
print("PASS")
