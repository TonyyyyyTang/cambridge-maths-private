"""Audit check for IB/2008/P2/q5D (Claude Opus 5.5 fresh auditor)."""
import sympy as sp
r, h, lam, A = sp.symbols('r h lambda A', positive=True)
V = sp.pi*r**2*h
g = 2*sp.pi*r**2 + 2*sp.pi*r*h - A
F = V - lam*g
sols = sp.solve([sp.diff(F, r), sp.diff(F, h), g], [r, h, lam], dict=True)
print("Lagrange stationary points:", sols)
assert len(sols) == 1
s = sols[0]
assert sp.simplify(s[h] - 2*s[r]) == 0 and sp.simplify(s[lam] - s[r]/2) == 0
Vmax = sp.simplify(V.subs(s))
print("V at stationary point:", Vmax)
assert sp.simplify(Vmax - A**sp.Rational(3, 2)/(3*sp.sqrt(6*sp.pi))) == 0
assert sp.simplify(Vmax**2 - A**3/(54*sp.pi)) == 0
print("=> h = 2r, r = sqrt(A/(6 pi)), V_max = A^(3/2)/(3 sqrt(6 pi)) = sqrt(A^3/(54 pi))")

# Global maximality: eliminate h, V(r) = A r/2 - pi r^3 on 0 < r < sqrt(A/(2 pi))
Vr = sp.expand(V.subs(h, sp.solve(g, h)[0]))
print("V(r) on constraint:", Vr)
assert sp.simplify(Vr - (A*r/2 - sp.pi*r**3)) == 0
crit = sp.solve(sp.diff(Vr, r), r)
print("critical r:", crit, " V'' =", sp.diff(Vr, r, 2))
rmax = sp.sqrt(A/(2*sp.pi))
print("endpoint values:", sp.limit(Vr, r, 0), sp.simplify(Vr.subs(r, rmax)))
# numerical brute force for A = 1
import numpy as np
rs = np.linspace(1e-9, float(sp.sqrt(1/(2*np.pi))), 200001)
Vs = rs/2 - np.pi*rs**3
print("numeric max (A=1):", Vs.max(), " formula:", float(Vmax.subs(A, 1)))
assert abs(Vs.max() - float(Vmax.subs(A, 1))) < 1e-10
print("ALL CHECKS PASSED")
