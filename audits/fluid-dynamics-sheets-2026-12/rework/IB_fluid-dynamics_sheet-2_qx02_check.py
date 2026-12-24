"""Audit check: falling film on a vertical wall, sheet 2 q2."""
import sympy as sp
import numpy as np
from scipy.integrate import solve_bvp, quad

y = sp.symbols("y", real=True)
rho, mu, g, h = sp.symbols("rho mu g h", positive=True)
f = sp.Function("u")
s = sp.dsolve(sp.Eq(mu * f(y).diff(y, 2) + rho * g, 0), f(y),
              ics={f(0): 0, f(y).diff(y).subs(y, h): 0}).rhs
u = rho * g / (2 * mu) * y * (2 * h - y)
assert sp.simplify(s - u) == 0
Q = sp.integrate(u, (y, 0, h))
assert sp.simplify(Q - rho * g * h**3 / (3 * mu)) == 0
print("u =", sp.factor(s)); print("Q =", sp.simplify(Q))
assert sp.simplify(u.subs(y, h) - rho * g * h**2 / (2 * mu)) == 0
assert sp.simplify(mu * u.diff(y).subs(y, 0) - rho * g * h) == 0
# dissipation equals the rate of working of gravity
assert sp.simplify(sp.integrate(mu * u.diff(y)**2, (y, 0, h)) - rho * g * Q) == 0
print("surface speed, wall stress = weight, energy balance: ok")
R, M, G, L = 1.3, 0.7, 9.81, 0.4
x = np.linspace(0, L, 11)
b = solve_bvp(lambda x, w: np.vstack([w[1], -R * G / M * np.ones_like(x)]),
              lambda a, c: np.array([a[0], c[1]]), x, np.zeros((2, 11)), tol=1e-10)
q = quad(lambda t: b.sol(t)[0], 0, L)[0]
print("numerical Q", q, "formula", R * G * L**3 / (3 * M))
assert abs(q - R * G * L**3 / (3 * M)) < 1e-8
print("ALL OK")
