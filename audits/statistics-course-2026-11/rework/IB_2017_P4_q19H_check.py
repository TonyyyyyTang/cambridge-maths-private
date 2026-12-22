"""Density (2 theta x + 1 - theta) on [0,1]: size and power of {x > 1 - alpha}."""
import sympy as sp
import numpy as np
from scipy.optimize import linprog
x, t, al = sp.symbols('x theta alpha', real=True)
f = 2*t*x + 1 - t
assert sp.integrate(f, (x, 0, 1)) == 1
assert sp.simplify(f.subs(x, 0) - (1 - t)) == 0 and sp.simplify(f.subs(x, 1) - (1 + t)) == 0
size = sp.integrate(f.subs(t, 0), (x, 1 - al, 1))
assert sp.simplify(size - al) == 0
power = sp.integrate(f, (x, 1 - al, 1))
assert sp.simplify(power - (al + t*al*(1 - al))) == 0
assert sp.simplify(power.subs(t, 1) - (1 - (1 - al)**2)) == 0
# threshold: likelihood ratio at x = 1 - alpha
assert sp.simplify(f.subs(x, 1 - al) - (1 + t*(1 - 2*al))) == 0

# Independent optimality check: maximise power over all (randomised) tests that are
# constant on N equal cells, subject to size <= alpha.
N = 200
edges = np.linspace(0, 1, N + 1)
for th in (0.1, 0.5, 1.0):
    p1 = th*(edges[1:]**2 - edges[:-1]**2) + (1 - th)/N
    for a in (0.05, 0.1, 0.5, 0.9):
        r = linprog(-p1, A_ub=[np.ones(N)/N], b_ub=[a], bounds=[(0, 1)]*N)
        assert r.status == 0 and abs(-r.fun - (a + th*a*(1 - a))) < 1e-8
        phi = (edges[:-1] >= 1 - a - 1e-9).astype(float)
        assert abs(phi.mean() - a) < 1e-9 and np.allclose(r.x, phi, atol=1e-6)
print("PASS reject iff x > 1-alpha: size alpha, power alpha+theta*alpha*(1-alpha), optimal for each theta>0 tested")
