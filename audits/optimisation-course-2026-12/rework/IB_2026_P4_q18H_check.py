"""Blind audit check for IB/2026/P4/q18H (Claude Opus 5.5 fresh auditor).

(ii)  LP reformulation y=(u,v), M=[A,-A], a=b, c=1_{2n}: compare with brute force
      over all bases and check x*=u*-v* is feasible with ||x*||_1 = LP value.
(iii) basic (vertex) optimal solutions have <= m non-zeros; extreme-point
      characterisation (independent support columns) checked on the vertex.
(iv)  support-reduction argument executed on a lasso instance with duplicated
      columns, where an optimal solution with > m non-zeros exists.
"""
import itertools
import numpy as np
from scipy.optimize import linprog

rng = np.random.default_rng(20261213)


def l1_lp(A, b):
    m, n = A.shape
    M = np.hstack([A, -A])
    c = np.ones(2 * n)
    res = linprog(c, A_eq=M, b_eq=b, bounds=[(0, None)] * (2 * n), method="highs-ds")
    assert res.status == 0, res.message
    y = res.x
    return res.fun, y[:n] - y[n:], y, M


def brute(A, b):
    """min ||x||_1 over basic solutions x_B = A_B^{-1} b (|B| = m, A_B invertible)."""
    m, n = A.shape
    best = np.inf
    for B in itertools.combinations(range(n), m):
        AB = A[:, B]
        if abs(np.linalg.det(AB)) < 1e-10:
            continue
        xB = np.linalg.solve(AB, b)
        best = min(best, np.abs(xB).sum())
    return best


ok = True
for trial in range(200):
    m = int(rng.integers(1, 4))
    n = int(rng.integers(m + 1, 7))
    A = rng.integers(-4, 5, size=(m, n)).astype(float)
    if np.linalg.matrix_rank(A) < m:
        continue
    b = rng.integers(-5, 6, size=m).astype(float)
    val, x, y, M = l1_lp(A, b)
    assert np.allclose(A @ x, b, atol=1e-8)
    assert abs(np.abs(x).sum() - val) < 1e-8
    assert abs(val - brute(A, b)) < 1e-7, (val, brute(A, b))
    S = np.where(y > 1e-9)[0]
    assert len(S) <= m
    assert len(S) == 0 or np.linalg.matrix_rank(M[:, S]) == len(S)  # extreme point <=> independent columns
    assert np.count_nonzero(np.abs(x) > 1e-9) <= m
print("(ii)/(iii): 200 random instances: LP value = basis brute force, vertex support <= m: OK")


# (iv) lasso f(z) = 0.5||z - d||^2, A = [B, B] so splitting mass across duplicates keeps
# optimality but doubles the support.
def ista(A, d, gam, iters=200000):
    L = np.linalg.norm(A, 2) ** 2
    x = np.zeros(A.shape[1])
    for _ in range(iters):
        g = A.T @ (A @ x - d)
        z = x - g / L
        x = np.sign(z) * np.maximum(np.abs(z) - gam / L, 0)
    return x


def F(A, d, gam, x):
    return 0.5 * np.sum((A @ x - d) ** 2) + gam * np.abs(x).sum()


def reduce_support(A, x, tol=1e-12):
    x = x.copy()
    while True:
        S = np.where(np.abs(x) > tol)[0]
        if np.linalg.matrix_rank(A[:, S]) == len(S):
            return x
        # null vector of A_S
        _, _, Vt = np.linalg.svd(A[:, S])
        w = np.zeros_like(x)
        w[S] = Vt[-1]
        slope = np.sign(x[S]) @ w[S]
        assert abs(slope) < 1e-8, slope   # optimality forces zero slope
        if not np.any(x[S] * w[S] < 0):
            w = -w
        idx = S[x[S] * w[S] < 0]
        T = np.min(-x[idx] / w[idx])
        x = x + T * w
        x[np.abs(x) < 1e-10] = 0.0


m = 3
Bm = rng.normal(size=(m, 4))
A = np.hstack([Bm, Bm])
d = rng.normal(size=m) * 3
gam = 0.3
x0 = ista(Bm, d, gam)
xhat = np.concatenate([x0 / 2, x0 / 2])          # optimal for the duplicated problem
print("lasso base support:", np.count_nonzero(x0), " split support:", np.count_nonzero(xhat))
xs = reduce_support(A, xhat)
print("F(xhat) =", F(A, d, gam, xhat), " F(reduced) =", F(A, d, gam, xs))
print("reduced support:", np.count_nonzero(xs), "<= m =", m)
assert np.count_nonzero(xs) <= m
assert abs(F(A, d, gam, xhat) - F(A, d, gam, xs)) < 1e-9
assert np.allclose(A @ xs, A @ xhat)
# also: xhat is l1-optimal among {x : Ax = A xhat}
val, xl, _, _ = l1_lp(A, A @ xhat)
print("min l1 on {Ax = A xhat} =", val, " ||xhat||_1 =", np.abs(xhat).sum())
assert abs(val - np.abs(xhat).sum()) < 1e-6
print("(iv): support reduction keeps the objective and gives <= m non-zeros: OK")
