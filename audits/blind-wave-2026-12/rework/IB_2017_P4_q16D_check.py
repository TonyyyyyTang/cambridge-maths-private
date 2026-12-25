import sympy as sp, numpy as np, mpmath as mp
from scipy.linalg import eigh
x,E=sp.symbols('x E',positive=True); Y,P=sp.symbols('Y P')
f=2*sp.pi*Y*sp.sqrt(1+P**2); y=E*sp.cosh(x/E); s={Y:y,P:sp.diff(y,x)}
on=lambda e:e.subs(s)
num=lambda e,X,V: sp.N(e.subs({x:X,E:V}))
EL=on(sp.diff(f,Y))-sp.diff(on(sp.diff(f,P)),x)
A=on(sp.diff(f,Y,2))-sp.diff(on(sp.diff(f,Y,P)),x); B=on(sp.diff(f,P,2))
for X,V in[(.3,1.1),(.9,.7),(-1.2,2.)]:
    a=[num(EL,X,V),num(A+2*sp.pi/E*sp.sech(x/E)**2,X,V),num(B-2*sp.pi*E*sp.sech(x/E)**2,X,V)]
    print("EL, xi^2 coeff, xi'^2 coeff residuals",a); assert max(map(abs,a))<1e-12
# direct second derivative of F[y+eps xi] against 2 pi * int (xi_z^2-xi^2) sech^2 z dz
def test(Ev,L,xi,dxi):
    F=lambda e:mp.quad(lambda X:2*mp.pi*(Ev*mp.cosh(X/Ev)+e*xi(X))*mp.sqrt(1+(mp.sinh(X/Ev)+e*dxi(X))**2),[-L,0,L])
    h=mp.mpf('1e-3'); d2=(-F(2*h)+16*F(h)-30*F(0)+16*F(-h)-F(-2*h))/(12*h*h); d1=(F(h)-F(-h))/(2*h)
    q=2*mp.pi*mp.quad(lambda z:((Ev*dxi(Ev*z))**2-xi(Ev*z)**2)*mp.sech(z)**2,[-L/Ev,0,L/Ev])
    print("dF",mp.nstr(d1,5)," d2F numeric",mp.nstr(d2,10)," formula",mp.nstr(q,10)); assert abs(d2-q)<1e-7 and abs(d1)<1e-4
L=1.0
for Ev in(.6,1.3):
    test(Ev,L,lambda X:(L**2-X**2)*(1+X/3),lambda X:-2*X*(1+X/3)+(L**2-X**2)/3)
    test(Ev,L,lambda X:mp.cos(mp.pi*X/2/L),lambda X:-mp.pi/2/L*mp.sin(mp.pi*X/2/L))
# lowest eigenvalue changes sign at z tanh z=1
def lam(Z,N=1500):
    h=2*Z/N; m=-Z+h*(np.arange(N)+.5); w=1/np.cosh(m)**2; g=1/np.cosh(-Z+h*np.arange(1,N))**2
    K=np.diag((w[:-1]+w[1:])/h**2)-np.diag(w[1:-1]/h**2,1)-np.diag(w[1:-1]/h**2,-1)
    return eigh(K-np.diag(g),np.diag(g),eigvals_only=True,subset_by_index=[0,0])[0]
z0=float(mp.findroot(lambda z:z*mp.tanh(z)-1,1.2)); print("z tanh z=1 at",z0,[lam(z0+d) for d in(-.05,0,.05)])
assert lam(z0-.05)>0>lam(z0+.05) and abs(lam(z0))<1e-3
print("OK")
