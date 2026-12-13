"""Blind audit check for IB/2025/P1/q4C (Claude Opus 5.5 fresh auditor)."""
import numpy as np
import sympy as sp

# 1. Stationarity along great circles: d/dθ Q(cos θ x0 + sin θ v) at 0 equals 2 v^T A x0
th = sp.symbols('theta', real=True)
n = 3
A = sp.Matrix(n, n, lambda i, j: sp.Symbol(f'a{min(i,j)}{max(i,j)}', real=True))
x0 = sp.Matrix(sp.symbols('p0:3', real=True)); v = sp.Matrix(sp.symbols('v0:3', real=True))
x = sp.cos(th) * x0 + sp.sin(th) * v
Q = (x.T * A * x)[0]
d0 = sp.diff(Q, th).subs(th, 0)
assert sp.expand(d0 - 2 * (v.T * A * x0)[0]) == 0
print("dQ/dtheta at 0 = 2 v^T A x0: ok")

# 2. Numerical: maximiser of Q over sphere is top eigenvector, max = largest eigenvalue
rng = np.random.default_rng(20261213)
for trial in range(200):
    m = rng.integers(2, 7)
    B = rng.normal(size=(m, m)); S = (B + B.T) / 2
    # projected power iteration on S + c I (c makes it positive definite)
    c = abs(np.linalg.eigvalsh(S)).max() + 1
    y = rng.normal(size=m); y /= np.linalg.norm(y)
    for _ in range(5000):
        y = (S + c * np.eye(m)) @ y; y /= np.linalg.norm(y)
    E = y @ S @ y
    # random sampling never beats it
    Z = rng.normal(size=(2000, m)); Z /= np.linalg.norm(Z, axis=1)[:, None]
    assert (np.einsum('ij,jk,ik->i', Z, S, Z) <= E + 1e-9).all()
    assert np.linalg.norm(S @ y - E * y) < 1e-6
    assert abs(E - np.linalg.eigvalsh(S).max()) < 1e-8
print("200 random symmetric matrices: max over sphere = largest eigenvalue, maximiser is eigenvector: ok")

# 3. 2x2 case
t = sp.symbols('t', real=True)
A2 = sp.Matrix([[1, t], [t, 1]])
ev = A2.eigenvals()
print("eigenvalues of [[1,t],[t,1]]:", ev)
assert set(ev) == {1 + t, 1 - t}
E = 1 + sp.Abs(t)
for tv in [-3, -1, sp.Rational(-1, 2), 0, sp.Rational(1, 3), 2, 5]:
    assert E.subs(t, tv) == max(1 + tv, 1 - tv)
# E(t) = max over unit x of 1 + 2 t x1 x2 (sup of affine functions of t)
ph = np.linspace(0, 2 * np.pi, 20001)
for tv in np.linspace(-4, 4, 81):
    val = (1 + 2 * tv * np.cos(ph) * np.sin(ph)).max()
    assert abs(val - (1 + abs(tv))) < 1e-6
# convexity: midpoint inequality on a grid
ts = np.linspace(-5, 5, 401); Ef = 1 + np.abs(ts)
for i in range(0, 401, 7):
    for j in range(0, 401, 11):
        assert (1 + abs((ts[i] + ts[j]) / 2)) <= (Ef[i] + Ef[j]) / 2 + 1e-12
print("E(t) = 1 + |t| (= max(1+t, 1-t)); midpoint-convexity on grid: ok")
# eigenvectors
assert A2 * sp.Matrix([1, 1]) == (1 + t) * sp.Matrix([1, 1])
assert A2 * sp.Matrix([1, -1]) == (1 - t) * sp.Matrix([1, -1])
print("eigenvectors (1,1)/sqrt2 for 1+t, (1,-1)/sqrt2 for 1-t: ok")
