"""Blind audit check for IB/2025/P4/q18H (transportation problem).
Checks: (a) dual value = primal value and complementary slackness on random instances;
(b) rank of constraint matrix = m+n-1 and nondegenerate BFS has m+n-1 positive entries;
(c) a from-scratch NW-corner + MODI (u-v) transportation algorithm reaches the LP optimum;
(d) with integer supplies/demands the algorithm's optimum is integer and equals the LP optimum.
"""
import numpy as np
from fractions import Fraction
from scipy.optimize import linprog

rng = np.random.default_rng(20261213)

def constraint_matrix(m, n):
    A = np.zeros((m + n, m * n))
    for i in range(m):
        for j in range(n):
            A[i, i * n + j] = 1
            A[m + j, i * n + j] = 1
    return A

def lp_primal(c, s, d):
    m, n = c.shape
    A = constraint_matrix(m, n)
    r = linprog(c.ravel(), A_eq=A, b_eq=np.concatenate([s, d]), bounds=(0, None), method="highs-ds")
    assert r.status == 0
    return r.fun, r.x.reshape(m, n)

def lp_dual(c, s, d):
    m, n = c.shape
    # max sum l_i s_i + sum mu_j d_j  s.t. l_i + mu_j <= c_ij, free vars
    A = constraint_matrix(m, n).T
    r = linprog(-np.concatenate([s, d]), A_ub=A, b_ub=c.ravel(), bounds=(None, None), method="highs")
    assert r.status == 0
    return -r.fun, r.x[:m], r.x[m:]

def nw_corner(s, d):
    s = list(s); d = list(d); m, n = len(s), len(d)
    x = {}; i = j = 0
    while i < m and j < n:
        t = min(s[i], d[j]); x[(i, j)] = t; s[i] -= t; d[j] -= t
        if i == m - 1 and j == n - 1: break
        if s[i] == 0 and i < m - 1: i += 1
        else: j += 1
    return x  # dict of basic cells -> value (m+n-1 cells)

def duals(c, basis, m, n):
    lam = [None] * m; mu = [None] * n; lam[0] = 0
    changed = True
    while changed:
        changed = False
        for (i, j) in basis:
            if lam[i] is not None and mu[j] is None: mu[j] = c[i][j] - lam[i]; changed = True
            elif mu[j] is not None and lam[i] is None: lam[i] = c[i][j] - mu[j]; changed = True
    assert None not in lam and None not in mu, "basis not a spanning tree"
    return lam, mu

def cycle(basis, p, q):
    # find path in tree from row p to column q, alternating; return list of cells
    adj = {}
    for (i, j) in basis:
        adj.setdefault(('r', i), []).append((('c', j), (i, j)))
        adj.setdefault(('c', j), []).append((('r', i), (i, j)))
    start, goal = ('r', p), ('c', q)
    prev = {start: None}; stack = [start]
    while stack:
        v = stack.pop()
        for w, e in adj.get(v, []):
            if w not in prev: prev[w] = (v, e); stack.append(w)
    path = []; v = goal
    while prev[v] is not None:
        v0, e = prev[v]; path.append(e); v = v0
    return [(p, q)] + path[::-1][::-1]  # entering cell then cells from goal back to start

def transport(c, s, d):
    m, n = len(s), len(d)
    x = nw_corner(s, d)
    assert len(x) == m + n - 1
    it = 0
    while True:
        it += 1; assert it < 1000
        lam, mu = duals(c, x, m, n)
        best = None
        for i in range(m):
            for j in range(n):
                if (i, j) not in x:
                    rc = c[i][j] - lam[i] - mu[j]
                    if rc < 0 and (best is None or rc < best[0]): best = (rc, i, j)
        if best is None:
            return x, lam, mu, it
        _, p, q = best
        cyc = cycle(x, p, q)  # cyc[0] = entering (+), then alternate -, +, ...
        # cycle path from column q back to row p: cells alternate starting with a cell in column q (-)
        minus = cyc[1::2]; plus = cyc[2::2]
        theta = min(x[e] for e in minus)
        leave = min((e for e in minus if x[e] == theta))
        x[(p, q)] = 0
        for e in minus: x[e] -= theta
        for e in plus: x[e] += theta
        x[(p, q)] += theta
        del x[leave]

# sanity of the cycle sign pattern: rows/cols preserved
def total_cost(c, x):
    return sum(c[i][j] * v for (i, j), v in x.items())

print("(a)+(c) random real (generic, nondegenerate) instances")
maxgap = 0.0
for trial in range(300):
    m, n = rng.integers(2, 6), rng.integers(2, 6)
    s = rng.random(m) + 0.1; d = rng.random(n) + 0.1; d *= s.sum() / d.sum()
    c = rng.random((m, n)) * 10
    pv, px = lp_primal(c, s, d)
    dv, lam, mu = lp_dual(c, s, d)
    assert abs(pv - dv) < 1e-7
    rc = c - lam[:, None] - mu[None, :]
    assert rc.min() > -1e-8
    assert np.abs(rc * px).max() < 1e-7          # complementary slackness
    # (b) vertex returned by dual simplex has m+n-1 positive entries (generic data)
    assert (px > 1e-9).sum() == m + n - 1, ((px > 1e-9).sum(), m + n - 1)
    x, l2, m2, it = transport(c.tolist(), s.tolist(), d.tolist())
    assert len(x) == m + n - 1 and all(v > 1e-12 for v in x.values())
    X = np.zeros((m, n))
    for (i, j), v in x.items(): X[i, j] = v
    assert np.allclose(X.sum(1), s) and np.allclose(X.sum(0), d)
    maxgap = max(maxgap, abs(total_cost(c, x) - pv))
print("  300 instances: primal=dual, CS holds, |support|=m+n-1, algorithm cost matches LP; max gap", f"{maxgap:.2e}")

print("(b) rank of constraint matrix")
for m in range(1, 7):
    for n in range(1, 7):
        assert np.linalg.matrix_rank(constraint_matrix(m, n)) == m + n - 1
print("  rank = m+n-1 for all 1<=m,n<=6")

print("(d) integer data, exact Fraction arithmetic")
cnt = 0
for trial in range(300):
    m, n = int(rng.integers(2, 6)), int(rng.integers(2, 6))
    s = [int(v) for v in rng.integers(1, 20, m)]
    d = [int(v) for v in rng.integers(1, 20, n)]
    diff = sum(s) - sum(d)
    if diff > 0: d[-1] += diff
    else: s[-1] -= diff
    c = [[Fraction(int(v)) for v in row] for row in rng.integers(0, 30, (m, n))]
    x, lam, mu, it = transport(c, [Fraction(v) for v in s], [Fraction(v) for v in d])
    assert all(v.denominator == 1 and v >= 0 for v in x.values())
    pv, _ = lp_primal(np.array(c, dtype=float), np.array(s, float), np.array(d, float))
    assert abs(float(total_cost(c, x)) - pv) < 1e-6
    cnt += 1
print(f"  {cnt} integer instances: algorithm optimum integer-valued and equal to LP optimum")
print("ALL CHECKS PASSED")
