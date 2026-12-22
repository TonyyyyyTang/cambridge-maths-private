"""Blind audit check: sliding bar in a decaying field."""
import numpy as np, sympy as sp
from scipy.integrate import solve_ivp
t = sp.Symbol('t', nonnegative=True)
B0, L, R, m, x0, u, s = sp.symbols('B_0 L R m x_0 u s', positive=True)
X = sp.Function('x')(t)
B = B0 / (1 + t)
I = -sp.diff(B * L * X, t) / R
F = (I * L * sp.Matrix([0, 1, 0])).cross(sp.Matrix([0, 0, B]))     # current along +y in the bar
assert F[1] == 0 and F[2] == 0
al = B0**2 * L**2 / (m * R)
assert sp.simplify(F[0] / m - (-al * sp.diff(X, t) / (1 + t)**2 + al * X / (1 + t)**3)) == 0
ode = lambda f: sp.diff(f, t, 2) + sp.diff(f, t) / (1 + t)**2 - f / (1 + t)**3
assert sp.simplify(ode(1 + t)) == 0
assert sp.simplify(ode((1 + t) * sp.exp(1 / (1 + t)))) == 0
sol = x0 * (1 + t) * sp.exp(-t / (1 + t)); v = sp.diff(sol, t)
assert sp.simplify(ode(sol)) == 0 and sol.subs(t, 0) == x0 and sp.simplify(v.subs(t, 0)) == 0
assert sp.simplify(v - x0 * t / (1 + t) * sp.exp(-t / (1 + t))) == 0
assert sp.simplify(sp.diff(v, t) - x0 * sp.exp(-t / (1 + t)) / (1 + t)**3) == 0
assert sp.limit(v, t, sp.oo) == x0 * sp.exp(-1)
assert sp.limit(sol - x0 * (t + 2) / sp.E, t, sp.oo) == 0
Is = I.subs(X, sol).doit()
assert sp.simplify(Is - B0 * L * x0 / R * sp.exp(-t / (1 + t)) / (1 + t)**2) == 0
# work = integral of F v dt, with alpha = 1 (s = 1/(1+t)); heat for comparison
W = m * x0**2 * sp.exp(-2) * sp.integrate(sp.expand(sp.exp(2*s) * (1 - s) * s), (s, 0, 1))
assert sp.simplify(W - m * x0**2 * sp.exp(-2) / 2) == 0
H = m * x0**2 * sp.exp(-2) * sp.integrate(s**2 * sp.exp(2*s), (s, 0, 1))
assert sp.simplify(H - m * x0**2 * (1 - sp.exp(-2)) / 4) == 0
g = solve_ivp(lambda T, y: [y[1], -y[1]/(1+T)**2 + y[0]/(1+T)**3, y[1]*(-y[1]/(1+T)**2 + y[0]/(1+T)**3)],
              (0, 2000), [1.3, 0, 0], rtol=1e-11, atol=1e-13, dense_output=True)
for T in (0.5, 3, 50, 2000):
    assert abs(g.sol(T)[0] - 1.3*(1+T)*np.exp(-T/(1+T))) < 1e-6 * (1 + T)
assert abs(g.sol(2000)[1] - 1.3/np.e) < 1e-6
assert abs(g.sol(2000)[2] - 0.5*1.3**2/np.e**2) < 1e-6
print("PASS IB/2026/P2/q16D: alpha, solution, v_inf = x0/e, W = m x0^2/(2e^2), I > 0")
