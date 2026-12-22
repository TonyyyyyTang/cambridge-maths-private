"""Auditor's checks for IB/2006/P1/q2H."""
import math
import sympy as sp
from scipy.integrate import dblquad

x, y = sp.symbols('x y', positive=True)
inner = 1/sp.sqrt(1-x**2) - 1
assert sp.simplify(sp.diff(-1/y, y) - 1/y**2) == 0
A = sp.integrate(inner, (x, 0, sp.Rational(1, 2)))
assert sp.simplify(A - (sp.pi/6 - sp.Rational(1, 2))) == 0
print('area =', A, '=', sp.N(A, 12))
num, _ = dblquad(lambda v, u: 1/v**2, 0, 0.5, lambda u: math.sqrt(1-u*u), 1)
assert abs(num - float(A)) < 1e-10
print('numeric double integral = %.12f' % num)
# Gauss-Bonnet cross-check: triangle with vertices i, (1+i sqrt3)/2, infinity
ang = sp.acos(sp.Rational(1, 2))     # vertical against tangent (-sqrt3/2, 1/2)
tri = sp.pi - (sp.pi/2 + ang + 0)
cap = sp.integrate(1/y**2, (y, 1, sp.oo))*sp.Rational(1, 2)
assert sp.simplify(tri - cap - A) == 0
print('Gauss-Bonnet: triangle', tri, 'minus strip above y=1', cap)
print('ALL OK')
