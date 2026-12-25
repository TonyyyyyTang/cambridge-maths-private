"""Integral conventions, harmonicity, boundary values for q15A."""
import sympy as sp, numpy as np
from scipy.integrate import quad
x,y=sp.symbols('x y',real=True)
g=2*sp.I/sp.pi/(1+x**2)*(x*sp.sinh(1)*sp.cos(x)-sp.cosh(1)*sp.sin(x))
a=1-y
u=2*sp.I/sp.pi*(x*sp.sinh(a)*sp.cos(x)-a*sp.cosh(a)*sp.sin(x))/(x**2+a**2)
assert sp.simplify(sp.diff(u,x,2)+sp.diff(u,y,2))==0
assert sp.simplify(u.subs(y,0)-g)==0 and sp.simplify(u.subs(y,1))==0
gn=sp.lambdify(x,g,'numpy'); un=sp.lambdify((x,y),u,'numpy')
def inv(X,Y,sign):   # (1/2pi) int 2 sinh(s(1-Y)) e^{sign i s X} ds
    f=lambda s:2*np.sinh(s*(1-Y))
    return (quad(lambda s:f(s)*np.cos(s*X),-1,1)[0]+1j*sign*quad(lambda s:f(s)*np.sin(s*X),-1,1)[0])/(2*np.pi)
for X in (-4.3,.7,2.9):
    assert abs(inv(X,0,-1)-gn(X))<1e-12          # kernel e^{-isx}: printed g
    assert abs(inv(X,0,+1)+gn(X))<1e-12          # kernel e^{+isx}: MINUS printed g
    for Y in (.2,.6,.95): assert abs(inv(X,Y,-1)-un(X,Y))<1e-12
# independent check: Poisson kernel of the strip applied to g reproduces u
def pois(X,Y):
    K=lambda t:np.sin(np.pi*Y)/(2*(np.cosh(np.pi*t)-np.cos(np.pi*Y)))
    return 1j*quad(lambda t:K(t)*gn(X-t).imag,-12,12,points=[0],limit=400)[0]
for X,Y in ((.7,.3),(2.9,.6),(-1.4,.8)): assert abs(pois(X,Y)-un(X,Y))<1e-8,(pois(X,Y),un(X,Y))
print("all checks passed: printed g <-> kernel e^{-isx}; e^{+isx} gives -g; u harmonic, boundary values and Poisson integral agree")
