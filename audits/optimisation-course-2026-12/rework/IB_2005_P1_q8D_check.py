"""Blind audit check for IB/2005/P1/q8D: dual of the transportation problem.
Verifies on random instances (including degenerate integer ones) that
  min c.x (primal) = max sum a_i u_i + sum b_j v_j s.t. u_i + v_j <= c_ij (u, v free),
that complementary slackness x_ij (c_ij - u_i - v_j) = 0 holds at optimal pairs,
that a feasible x violating CS against any dual-feasible (u,v) is not optimal, and
symbolically that the Lagrangian rearranges as claimed."""
import numpy as np
import sympy as sp
from scipy.optimize import linprog

# symbolic Lagrangian identity for m=2, n=3
m, n = 2, 3
x = sp.Matrix(m, n, lambda i, j: sp.Symbol(f"x{i}{j}"))
c = sp.Matrix(m, n, lambda i, j: sp.Symbol(f"c{i}{j}"))
a = sp.symbols("a0:2"); b = sp.symbols("b0:3"); u = sp.symbols("u0:2"); v = sp.symbols("v0:3")
L = sum(c[i, j] * x[i, j] for i in range(m) for j in range(n)) \
    + sum(u[i] * (a[i] - sum(x[i, j] for j in range(n))) for i in range(m)) \
    + sum(v[j] * (b[j] - sum(x[i, j] for i in range(m))) for j in range(n))
R = sum((c[i, j] - u[i] - v[j]) * x[i, j] for i in range(m) for j in range(n)) \
    + sum(u[i] * a[i] for i in range(m)) + sum(v[j] * b[j] for j in range(n))
assert sp.expand(L - R) == 0
print("Lagrangian identity L = sum (c_ij-u_i-v_j) x_ij + sum a_i u_i + sum b_j v_j: OK")

rng = np.random.default_rng(2005)
def A_eq(m, n):
    A = np.zeros((m + n, m * n))
    for i in range(m):
        for j in range(n):
            A[i, i * n + j] = 1; A[m + j, i * n + j] = 1
    return A

worst = 0
for trial in range(400):
    m, n = int(rng.integers(1, 6)), int(rng.integers(1, 6))
    if trial % 2:
        a_ = rng.integers(0, 6, m).astype(float); b_ = rng.integers(0, 6, n).astype(float)
        diff = a_.sum() - b_.sum()
        if diff > 0: b_[-1] += diff
        else: a_[-1] -= diff
    else:
        a_ = rng.random(m); b_ = rng.random(n); b_ *= a_.sum() / b_.sum()
    C = rng.integers(-5, 10, (m, n)).astype(float)
    A = A_eq(m, n)
    P = linprog(C.ravel(), A_eq=A, b_eq=np.concatenate([a_, b_]), bounds=(0, None), method="highs")
    D = linprog(-np.concatenate([a_, b_]), A_ub=A.T, b_ub=C.ravel(), bounds=(None, None), method="highs")
    assert P.status == 0 and D.status == 0
    assert abs(P.fun + D.fun) < 1e-7
    uu, vv = D.x[:m], D.x[m:]
    red = C - uu[:, None] - vv[None, :]
    assert red.min() > -1e-8
    assert np.abs(red * P.x.reshape(m, n)).max() < 1e-7
    worst = max(worst, abs(P.fun + D.fun))
print(f"400 instances (half degenerate integer data, costs may be negative): primal = dual, CS holds; max gap {worst:.1e}")

# a feasible but non-optimal x: CS must fail for the optimal dual
C = np.array([[1., 3.], [2., 1.]]); a_ = np.array([1., 1.]); b_ = np.array([1., 1.])
xbad = np.array([[0., 1.], [1., 0.]])     # cost 5, optimum is identity with cost 2
D = linprog(-np.concatenate([a_, b_]), A_ub=A_eq(2, 2).T, b_ub=C.ravel(), bounds=(None, None), method="highs")
red = C - D.x[:2, None] - D.x[None, 2:]
print("example: optimum value", -D.fun, "; x_bad cost", (C * xbad).sum(), "; max |x_bad*(c-u-v)| =", np.abs(red * xbad).max())
assert -D.fun == 2 and np.abs(red * xbad).max() > 0
print("ALL CHECKS PASSED")
