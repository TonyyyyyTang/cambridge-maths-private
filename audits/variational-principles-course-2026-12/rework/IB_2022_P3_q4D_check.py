"""Blind audit check for IB/2022/P3/q4D (Claude Opus 5.5 fresh auditor)."""
import sympy as sp
import numpy as np
from scipy.optimize import minimize

x, y, z, lam = sp.symbols('x y z lambda', real=True)

# Part 1: min x^2+y^2+z^2 subject to z - x y = 1
F1 = x**2 + y**2 + z**2
G1 = z - x*y - 1
eqs1 = [sp.diff(F1, v) - lam*sp.diff(G1, v) for v in (x, y, z)] + [G1]
sol1 = sp.solve(eqs1, [x, y, z, lam], dict=True)
real1 = [s for s in sol1 if all(sp.im(v) == 0 for v in s.values())]
print("Part 1 Lagrange solutions (all):", sol1)
print("Part 1 real solutions:", real1, "values:", [F1.subs(s) for s in real1])
# identity on constraint surface: f = 1 + (x+y)^2 + x^2 y^2
f_on = F1.subs(z, 1 + x*y)
print("Part 1 identity f - [1+(x+y)^2+x^2y^2] =", sp.expand(f_on - (1 + (x + y)**2 + x**2*y**2)))
best = min(minimize(lambda p: p[0]**2 + p[1]**2 + (1 + p[0]*p[1])**2,
                    np.random.default_rng(k).normal(size=2)*3).fun for k in range(50))
print("Part 1 numerical min over 50 starts:", best)

# Part 2: max z - x y subject to x^2+y^2+z^2 = 1
F2 = z - x*y
G2 = x**2 + y**2 + z**2 - 1
eqs2 = [sp.diff(F2, v) - lam*sp.diff(G2, v) for v in (x, y, z)] + [G2]
sol2 = sp.solve(eqs2, [x, y, z, lam], dict=True)
print("Part 2 Lagrange solutions:", sol2, "values:", [F2.subs(s) for s in sol2])
# bound: z - xy <= z + (x^2+y^2)/2 = 1 - (1-z)^2/2 on the sphere
expr = (1 - (1 - z)**2/2) - (z - x*y)
print("Part 2 identity [1-(1-z)^2/2] - (z-xy) - [(x+y)^2/2 + (1-x^2-y^2-z^2)/2] =",
      sp.expand(expr - ((x + y)**2/2 + (1 - x**2 - y**2 - z**2)/2)))
rng = np.random.default_rng(0)
P = rng.normal(size=(2_000_000, 3)); P /= np.linalg.norm(P, axis=1)[:, None]
vals = P[:, 2] - P[:, 0]*P[:, 1]
print("Part 2 Monte Carlo max on sphere:", vals.max(), "min:", vals.min())
