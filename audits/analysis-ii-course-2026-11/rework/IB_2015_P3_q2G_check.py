"""Checks for the blind rework of IB/2015/P3/q2G.
The proof is abstract; this tests the splitting argument on g(x)=sin(x^2)/(1+x), limit 0."""
import numpy as np
import sympy as sp
x = sp.symbols('x', nonnegative=True)
g = sp.sin(x**2) / (1 + x)
assert sp.limit(g, x, sp.oo) == 0
assert sp.simplify(sp.diff(g, x) - (2*x*sp.cos(x**2)/(1+x) - sp.sin(x**2)/(1+x)**2)) == 0
# So |g'| <= 2+1 = 3, giving a delta on the compact interval [0,A+1].
G = lambda t: np.sin(t**2) / (1 + t)
rng = np.random.default_rng(0)
for eps in (0.5, 0.1, 0.02):
    A = 2 / eps                      # |g(t)| <= 1/(1+t) < eps/2 for t >= A
    t = np.linspace(A, 50 * A, 400001)
    assert np.max(np.abs(G(t))) < eps / 2
    delta = min(1.0, eps / 3)
    u = rng.uniform(0, 3 * A, 400000)
    v = u + rng.uniform(0, delta, u.size) * (1 - 1e-12)
    assert np.all((v <= A + 1) | (u >= A))      # the case split is exhaustive
    assert np.max(np.abs(G(u) - G(v))) < eps
# A finite limit matters: g(t)=t^2 has |g(n+1/n)-g(n)| = 2+1/n^2.
n = sp.symbols('n', positive=True)
assert sp.expand((n + 1/n)**2 - n**2 - 2 - 1/n**2) == 0
print("PASS case split and delta on sin(x^2)/(1+x); t^2 contrast example")
