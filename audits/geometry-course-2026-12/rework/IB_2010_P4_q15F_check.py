"""Blind-audit checks for IB/2010/P4/q15F (Opus 5.6 auditor)."""
import math
import sympy as sp
import numpy as np
from scipy.integrate import solve_ivp, quad

t, a, R, r = sp.symbols('t a R r', real=True)
x, y = sp.symbols('x y', real=True)
E = 1/(1-x**2-y**2)

# 1. geodesic equations on the diameter at an arbitrary angle a
X, Y = sp.sin(t)*sp.cos(a), sp.sin(t)*sp.sin(a)
on = {x: X, y: Y}
v2 = sp.diff(X, t)**2+sp.diff(Y, t)**2
for c, C in ((x, X), (y, Y)):
    res = sp.diff(E.subs(on)*sp.diff(C, t), t)-sp.Rational(1, 2)*sp.diff(E, c).subs(on)*v2
    assert sp.simplify(res) == 0
assert sp.simplify(E.subs(on)*v2) == 1
print("geodesic equations and unit speed on every diameter: ok")

# 2. numerical geodesic from the origin stays on the diameter with r = sin t
def rhs(_, u):
    p, q, vx, vy = u
    w = 1-p*p-q*q           # E = exp(2f), grad f = (p,q)/w
    d = p*vx+q*vy
    s = vx*vx+vy*vy
    return [vx, vy, (-2*d*vx+p*s)/w, (-2*d*vy+q*s)/w]
sol = solve_ivp(rhs, [0, 1.4], [0, 0, math.cos(.7), math.sin(.7)], rtol=1e-11, atol=1e-12)
err = math.hypot(sol.y[0, -1]-math.sin(1.4)*math.cos(.7), sol.y[1, -1]-math.sin(1.4)*math.sin(.7))
assert err < 1e-6
print("numerical geodesic error at t=1.4: %.1e" % err)

# 3. radial length arcsin R < pi/2
for Rv in (.3, .9, .999999):
    assert abs(quad(lambda s: 1/math.sqrt(1-s*s), 0, Rv)[0]-math.asin(Rv)) < 1e-7
    assert math.asin(Rv) < math.pi/2
print("radial lengths = arcsin R < pi/2: ok")

# 4. area of r<=R is -pi log(1-R^2) -> infinity
A = -sp.pi*sp.log(1-R**2)
assert sp.simplify(sp.diff(A, R)-2*sp.pi*R/(1-R**2)) == 0 and A.subs(R, 0) == 0
assert sp.limit(A, R, 1, '-') == sp.oo
print("area(R) = -pi log(1-R^2), limit infinity: ok")

# 5. side remark: rho = arcsin r gives d rho^2 + tan^2(rho) d theta^2, tan rho >= rho
rho = np.linspace(1e-6, 1.57, 10000)
assert (np.tan(rho) >= rho).all()
print("tan(rho) >= rho sampled: ok")
print("ALL CHECKS PASSED")
