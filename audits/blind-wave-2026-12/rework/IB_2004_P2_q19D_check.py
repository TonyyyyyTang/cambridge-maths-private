import sympy as sp, numpy as np
from scipy.linalg import eigh_tridiagonal
x=sp.symbols('x',real=True); m,h,w=sp.symbols('m hbar omega',positive=True)
f=sp.Function('f')(x); psi=sp.Function('psi')(x)
p=lambda q:-sp.I*h*sp.diff(q,x)
Hop=lambda q,f:(lambda r:(p(r)+sp.I*f*r)/(2*m))(p(q)-sp.I*f*q)
V=(f**2-h*sp.diff(f,x))/(2*m)
assert sp.simplify(sp.expand(Hop(psi,f)-(-h**2/(2*m)*sp.diff(psi,x,2)+V*psi)))==0
F=sp.Function('F')(x); assert sp.simplify(Hop(sp.exp(-F/h),sp.diff(F,x)).doit())==0
p0=(m*w/(sp.pi*h))**sp.Rational(1,4)*sp.exp(-m*w*x**2/(2*h))
osc=-h**2/(2*m)*sp.diff(p0,x,2)+m*w**2*x**2/2*p0
assert sp.simplify(osc/p0-h*w/2)==0 and sp.simplify(sp.integrate(p0**2,(x,-sp.oo,sp.oo)))==1
# numerical spectra (hbar=m=1) of -1/2 d^2 + (f^2-f')/2
def low(f,fp,L,N=6000):
    X=np.linspace(-L,L,N); d=X[1]-X[0]
    return eigh_tridiagonal(1/d**2+(f(X)**2-fp(X))/2,-.5/d**2*np.ones(N-1),select='i',select_range=(0,2))[0]
r={'f=x (expect 0,1,2)':low(lambda X:X,lambda X:1+0*X,9),
   'f=x^3-2x':low(lambda X:X**3-2*X,lambda X:3*X**2-2,5),
   'f=-x^3 (psi0 not normalisable)':low(lambda X:-X**3,lambda X:-3*X**2,5),
   'f=x^2 (even degree)':low(lambda X:X**2,lambda X:2*X,7)}
for k,v in r.items(): print(k,np.round(v,5))
a,b,c,d=r.values()
assert np.allclose(a,[0,1,2],atol=1e-4) and abs(b[0])<1e-4<b[1] and c[0]>.1 and d[0]>.1
print("all checks passed")
