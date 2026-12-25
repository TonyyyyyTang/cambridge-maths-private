import sympy as sp, numpy as np
x=sp.symbols('x',real=True)
I=lambda y,b: sp.simplify(sp.integrate(sp.expand(sp.diff(y,x)**2-y**2),(x,0,b)))
# (iii) I=J numerically for several admissible y; both positive
from scipy.integrate import quad
for y in [x*(1-x),sp.sin(3*sp.pi*x),x**2*(1-x)*sp.exp(2*x),sp.sin(sp.pi*x)-3*x*(1-x)**2]:
    d=sp.diff(y,x)
    f=sp.lambdify(x,d**2-y**2); g=sp.lambdify(x,(d+y*sp.tan(x))**2)
    a,b=quad(f,0,1)[0],quad(g,0,1)[0]; h=quad(sp.lambdify(x,d**2),0,1)[0]
    assert abs(a-b)<1e-9 and a>=h/2>0; print('I,J =',a,b)
# integrand difference is an exact derivative
Y=sp.Function('y')(x)
assert sp.simplify(sp.expand((Y.diff(x)+Y*sp.tan(x))**2-(Y.diff(x)**2-Y**2)-sp.diff(Y**2*sp.tan(x),x)))==0
# (v)
v=I(x*(2*sp.pi-x),2*sp.pi); print('I[x(2pi-x)] =',sp.factor(v),'=',float(v),'; printed:',float(-sp.Rational(8,15)*(2*sp.pi**2-5)))
assert sp.simplify(v+sp.Rational(8,15)*sp.pi**3*(2*sp.pi**2-5))==0
print('I[sin x], I[sin(x/2)] on [0,2pi]:',I(sp.sin(x),2*sp.pi),I(sp.sin(x/2),2*sp.pi))
assert I(sp.sin(x),2*sp.pi)==0 and I(sp.sin(x/2),2*sp.pi)==-3*sp.pi/4
# lowest Dirichlet eigenvalue of -d2-1 on [0,L]
for L in (1,2*np.pi):
    n=800;h=L/n;A=(np.diag(2*np.ones(n-1))-np.diag(np.ones(n-2),1)-np.diag(np.ones(n-2),-1))/h**2-np.eye(n-1)
    e=np.linalg.eigvalsh(A)[:3];print('L',L,'lowest eigenvalues',e); assert (e[0]>0)==(L==1)
print('PASS')
