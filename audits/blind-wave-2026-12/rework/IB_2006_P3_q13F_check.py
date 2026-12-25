import sympy as sp, numpy as np
from scipy.optimize import brentq
x,y=sp.symbols('x y',real=True)
F=sp.Matrix([x**3-x-y**2,y]); J=sp.factor(F.jacobian([x,y]).det()); print("det DF =",J)
assert set(sp.solve(J,x))=={1/sp.sqrt(3),-1/sp.sqrt(3)}
print("x^3-x>=0 :",sp.solve_univariate_inequality(x**3-x>=0,x,relational=False))
# failure of injectivity arbitrarily near x=+-1/sqrt3
for s in(1,-1):
    c=s/np.sqrt(3); h=lambda t:t**3-t
    for e in(1e-1,1e-2,1e-3):
        v=h(c-e); w=brentq(lambda t:h(t)-v,c+e/2,c+2*e) ; assert abs(h(w)-v)<1e-12 and w>c>c-e
print("two preimages found on either side of x=+-1/sqrt3")
p=lambda t:brentq(lambda s:s**3-s-t*t,1,2+abs(t))
for t in np.linspace(-20,20,81):
    r=[z.real for z in np.roots([1,0,-1,-t*t]) if abs(z.imag)<1e-9 and z.real>.9]; assert len(r)==1 and abs(r[0]-p(t))<1e-7
    d=(p(t+1e-4)-p(t-1e-4))/2e-4; assert abs(d-2*t/(3*p(t)**2-1))<1e-5
print("p unique, >=1, p'=2y/(3p^2-1) confirmed numerically; p(0) =",p(0.))
