"""Green's 2nd identity on an ellipse; half-plane kernel symbolically; Poisson formula on known harmonic functions."""
import numpy as np, sympy as sp
from scipy.integrate import quad
x, y, x0, r, th = sp.symbols('x y x0 r theta', real=True); y0 = sp.symbols('y0', positive=True)
# identity on ellipse x=2cos, y=sin
p, q = x**3*y+y**2+x, x**2*y**2-x+3*y
lap = lambda u: sp.diff(u, x, 2)+sp.diff(u, y, 2)
E = {x: 2*r*sp.cos(th), y: r*sp.sin(th)}
lhs = sp.integrate(sp.integrate(sp.expand((p*lap(q)-q*lap(p)).subs(E, simultaneous=True)*2*r), (r, 0, 1)), (th, 0, 2*sp.pi))
B = {x: 2*sp.cos(th), y: sp.sin(th)}          # n ds = (cos th, 2 sin th) dth
F = [p*sp.diff(q, s)-q*sp.diff(p, s) for s in (x, y)]
rhs = sp.integrate(sp.expand((F[0]*sp.cos(th)+F[1]*2*sp.sin(th)).subs(B, simultaneous=True)), (th, 0, 2*sp.pi))
assert sp.simplify(lhs-rhs) == 0 and lhs != 0
G = (sp.log((x-x0)**2+(y-y0)**2)-sp.log((x-x0)**2+(y+y0)**2))/(4*sp.pi)
assert G.subs(y, 0) == 0 and sp.simplify(lap(G)) == 0
dn = sp.simplify(-sp.diff(G, y).subs(y, 0)); K = y0/(sp.pi*((x-x0)**2+y0**2))
assert sp.simplify(dn-K) == 0
grad2 = sp.diff(G, x)**2+sp.diff(G, y)**2
assert sp.simplify(grad2-y0**2/sp.pi**2/(((x-x0)**2+(y-y0)**2)*((x-x0)**2+(y+y0)**2))) == 0
# known decaying harmonic functions Im/Re of 1/(z+i), 1/(z+2i)^2
for h in (lambda z: (1/(z+1j)).real, lambda z: (1/(z+1j)).imag, lambda z: (1/(z+2j)**2).real):
    for a, b in ((0.3, 0.7), (-2, 0.1), (1.5, 3)):
        s = lambda u: h(a+b*np.tan(u)+0j)/np.pi     # x = x0 + y0 tan u
        assert abs(quad(s, -np.pi/2, np.pi/2, limit=400)[0]-h(complex(a, b))) < 1e-9
print("PASS: identity on ellipse =", lhs, "; dG/dn = y0/(pi((x-x0)^2+y0^2)); Poisson formula reproduces 3 harmonic functions")
