"""Blind audit check for IB/2009/P3/q15A (Claude Opus 5.5 fresh auditor)."""
import sympy as sp
from sympy.calculus.euler import euler_equations

r, lam, R1, R2, phi1, A, B = sp.symbols('r lambda R_1 R_2 phi_1 A B', positive=True)
phi = sp.Function('phi')

# 3D Euler-Lagrange equation
L3 = (sp.Rational(1, 2) * phi(r).diff(r)**2 + phi(r)**2 / (2 * lam**2)) * r**2
el3 = euler_equations(L3, phi(r), r)[0].lhs
mine3 = sp.diff(r**2 * phi(r).diff(r), r) - r**2 * phi(r) / lam**2   # (r^2 phi')' - r^2 phi/lam^2
assert sp.simplify(el3 + mine3) == 0 or sp.simplify(el3 - mine3) == 0
eq1 = sp.diff(r * phi(r), r, 2) / r - phi(r) / lam**2
assert sp.simplify(mine3 / r**2 - eq1) == 0
print("3D EL: (r^2 phi')' - r^2 phi/lambda^2 = 0  <=>  (1/r)(r phi)'' - phi/lambda^2 = 0 : ok")

# General solution
gen = (A * sp.exp(r / lam) + B * sp.exp(-r / lam)) / r
assert sp.simplify(eq1.subs(phi(r), gen).doit()) == 0
print("phi = (A e^{r/lam} + B e^{-r/lam})/r satisfies (1): ok")
# dsolve confirmation
sol = sp.dsolve(sp.Eq(eq1 * r, 0), phi(r))
print("dsolve:", sol)

# Boundary-value solution
part = phi1 * R1 * sp.sinh((R2 - r) / lam) / (r * sp.sinh((R2 - R1) / lam))
assert sp.simplify(eq1.subs(phi(r), part).doit()) == 0
assert sp.simplify(part.subs(r, R1) - phi1) == 0
assert sp.simplify(part.subs(r, R2)) == 0
print("phi = phi1 R1 sinh((R2-r)/lam) / (r sinh((R2-R1)/lam)) satisfies (1) and BCs: ok")

# 2D (cylindrical) Euler-Lagrange equation
L2 = (sp.Rational(1, 2) * phi(r).diff(r)**2 + phi(r)**2 / (2 * lam**2)) * r
el2 = euler_equations(L2, phi(r), r)[0].lhs
mine2 = sp.diff(r * phi(r).diff(r), r) - r * phi(r) / lam**2
assert sp.simplify(el2 + mine2) == 0 or sp.simplify(el2 - mine2) == 0
print("2D EL: (1/r)(r phi')' - phi/lambda^2 = 0 : ok")
# Its solutions are modified Bessel functions of order 0
for f in (sp.besseli(0, r / lam), sp.besselk(0, r / lam)):
    res = (sp.diff(r * sp.diff(f, r), r) / r - f / lam**2)
    val = [sp.N(res.subs({r: rv, lam: lv})) for rv, lv in [(0.7, 1.3), (2.5, 0.4), (4.0, 2.0)]]
    assert all(abs(x) < 1e-10 for x in val), val
print("I_0(r/lam), K_0(r/lam) solve the 2D equation (numerical check): ok")

# Minimality: second variation is positive definite (integrand of delta^2 E is (eta'^2 + eta^2/lam^2) r^2 >= 0)
print("Second variation integrand: (eta'^2 + eta^2/lambda^2) r^2 >= 0, so stationary point is the minimum")
