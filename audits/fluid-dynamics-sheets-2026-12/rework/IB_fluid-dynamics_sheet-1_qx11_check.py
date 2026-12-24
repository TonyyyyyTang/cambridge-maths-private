"""Audit check: maximum rise of water up an arm, sheet 1 q11."""
import sympy as sp
import numpy as np
from scipy.optimize import minimize_scalar

U, g, rho, pa = sp.symbols("U g rho p_a", positive=True)
q, z = sp.symbols("q zeta", real=True)
H = lambda speed, height: pa + rho * speed**2 / 2 + rho * g * height
zeta = sp.solve(sp.Eq(H(U, 0), H(q, z)), z)[0]
assert sp.simplify(zeta - (U**2 - q**2) / (2 * g)) == 0
crit = sp.solve(sp.diff(zeta, q), q)
assert crit == [0] and sp.diff(zeta, q, 2) == -1 / g
top = sp.simplify(zeta.subs(q, 0))
print("zeta(q) =", zeta, "; maximum at q = 0:", top)
for G in (sp.Rational(981, 100), sp.Integer(10)):
    v = top.subs({U: 1, g: G})
    print("g =", G, ": rise =", v, "=", sp.N(v, 5), "m")
# independent route: numerical maximisation over the surface speed
r = minimize_scalar(lambda s: -(1 - s * s) / (2 * 9.81), bounds=(0, 1.5), method="bounded")
assert abs(-r.fun - 1 / 19.62) < 1e-9
print("numerical maximum:", -r.fun, "at speed", r.x)
# second independent route: a particle thrown up at 1 m/s
t = np.linspace(0, 0.3, 300001)
assert abs((t - 0.5 * 9.81 * t**2).max() - 1 / 19.62) < 1e-9
print("ALL OK")
