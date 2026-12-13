"""Blind audit check for IB/2011/P1/q8H (Claude Opus 5.5 fresh auditor)."""
from fractions import Fraction as F
import itertools
import numpy as np
from scipy.optimize import linprog
import sympy as sp

A = [[2, 4, 1], [3, 4, 3]]; b = [10, 6]; c = [6, 8, 3]

# Exact certificates
y = [F(0), F(2)]
ATy = [sum(A[i][j]*y[i] for i in range(2)) for j in range(3)]
print("A^T y =", ATy, ">= c:", all(ATy[j] >= c[j] for j in range(3)), " b^T y =", sum(b[i]*y[i] for i in range(2)))
for x in ([F(2), 0, 0], [0, F(3, 2), 0], [F(1), F(3, 4), 0]):
    Ax = [sum(A[i][j]*x[j] for j in range(3)) for i in range(2)]
    print("x =", x, "Ax =", Ax, "feasible:", all(Ax[i] <= b[i] for i in range(2)), " c^T x =", sum(c[j]*x[j] for j in range(3)))

# Enumerate all basic solutions of the standard form with slacks (exact)
M = sp.Matrix([[2, 4, 1, 1, 0], [3, 4, 3, 0, 1]]); rhs = sp.Matrix(b)
cc = sp.Matrix([6, 8, 3, 0, 0])
best = None
for S in itertools.combinations(range(5), 2):
    Bm = M[:, list(S)]
    if Bm.det() == 0:
        continue
    xb = Bm.solve(rhs)
    if all(v >= 0 for v in xb):
        x = [0]*5
        for k, s in enumerate(S): x[s] = xb[k]
        val = sum(cc[j]*x[j] for j in range(5))
        print("BFS basis", S, "x =", x, "value", val)
        best = val if best is None else max(best, val)
print("max over BFS =", best)

# scipy primal and dual
p = linprog(-np.array(c), A_ub=A, b_ub=b, bounds=[(0, None)]*3, method='highs')
d = linprog(np.array(b), A_ub=-np.array(A).T, b_ub=-np.array(c), bounds=[(0, None)]*2, method='highs')
print("scipy primal max =", -p.fun, "x =", p.x)
print("scipy dual min =", d.fun, "y =", d.x)

# Random check of weak duality (part (i))
rng = np.random.default_rng(0)
viol = 0
for _ in range(2000):
    m, n = rng.integers(1, 5), rng.integers(1, 5)
    Ar = rng.normal(size=(m, n)); xr = rng.random(n); yr = rng.random(m)
    br = Ar @ xr + rng.random(m); cr = Ar.T @ yr - rng.random(n)
    if cr @ xr > br @ yr + 1e-12: viol += 1
print("weak-duality violations in 2000 random feasible pairs:", viol)
assert best == 12 and abs(-p.fun - 12) < 1e-9 and abs(d.fun - 12) < 1e-9 and viol == 0
print("ALL CHECKS PASSED")
