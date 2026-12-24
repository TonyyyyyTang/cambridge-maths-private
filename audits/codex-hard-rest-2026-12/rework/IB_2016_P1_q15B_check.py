import numpy as np, sympy as sp
from scipy.linalg import eigh_tridiagonal
x,a,m,h,t=sp.symbols('x a m hbar t',positive=True)
p0=4/sp.sqrt(5*a)*sp.sin(sp.pi*x/a)**3
assert sp.simplify(sp.integrate(sp.expand((p0**2).rewrite(sp.exp)),(x,0,a)))==1
E=sp.simplify(sp.integrate(sp.expand((h**2/(2*m)*sp.diff(p0,x)**2).rewrite(sp.exp)),(x,0,a))); print("<E> =",E)
assert sp.simplify(E-9*sp.pi**2*h**2/(10*m*a**2))==0
w=sp.pi**2*h/(2*m*a**2)
P=(3*sp.sin(sp.pi*x/a)*sp.exp(-sp.I*w*t)-sp.sin(3*sp.pi*x/a)*sp.exp(-9*sp.I*w*t))/sp.sqrt(5*a)
assert sp.simplify(sp.I*h*sp.diff(P,t)+h**2/(2*m)*sp.diff(P,x,2))==0
assert sp.simplify(sp.expand_trig(P.subs(t,0)-p0))==0; print("psi(x,t): TDSE and initial data OK")
# (b) hbar=m=a=1: count eigenvalues below U0 of a finite-difference well on [0,L]
def count(R,L=60,n=60000):
    U0=R*R/2; d=L/n; X=d*np.arange(1,n); V=np.where(X<1,0,U0)
    e=eigh_tridiagonal(1/d**2+V,-.5/d**2*np.ones(n-2),select='v',select_range=(0,U0*(1-1e-9)),eigvals_only=True); return len(e)
for c,want in ((.4,0),(.47,0),(.55,1),(1,1),(1.45,1),(1.55,2),(2.45,2),(2.55,3)):
    N=count(c*np.pi); print(f"sqrt(2mU0)a/hbar={c}pi: bound states {N}"); assert N==want
# equality R=3pi/2: g=xi^2+(xi cot xi)^2 -R^2 with cot<0 on (pi/2,pi): one root; on (3pi/2,2pi) g>0
R=1.5*np.pi; f=lambda s:s*s/np.sin(s)**2-R*R
s1=np.linspace(np.pi/2+1e-9,np.pi-1e-9,200001); s2=np.linspace(R+1e-6,2*np.pi-1e-9,200001)
print("U0 = upper endpoint: roots",np.sum(np.diff(np.sign(f(s1)))!=0),"and",np.sum(f(s2)<=0)); assert np.sum(np.diff(np.sign(f(s1)))!=0)==1 and np.all(f(s2)>0)
print("ALL OK")
