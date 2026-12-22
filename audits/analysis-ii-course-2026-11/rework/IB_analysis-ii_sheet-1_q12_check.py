"""Checks for the blind rework of IB/analysis-ii/sheet-1/q12: f_n(x)=min(|x|,n)^2."""
import numpy as np
import sympy as sp
f = lambda n, t: np.minimum(np.abs(t), n) ** 2
rng = np.random.default_rng(1)
for n in (1, 2, 5, 20):
    u, v = rng.uniform(-3 * n, 3 * n, (2, 300000))
    assert np.all(np.abs(f(n, u) - f(n, v)) <= 2 * n * np.abs(u - v) + 1e-9)   # 2n-Lipschitz
    w = np.linspace(-n, n, 1001)
    assert np.allclose(f(n, w), w**2)                       # equals x^2 on [-n,n]
    assert (2 * n) ** 2 - f(n, 2.0 * n) == 3 * n**2         # sup|f_n-f| >= 3n^2: not uniform
N = sp.symbols('N', positive=True)
gap = sp.expand((N + 1/N)**2 - N**2)
assert sp.simplify(gap - (2 + 1/N**2)) == 0
assert sp.limit(1/N, N, sp.oo) == 0
assert all(gap.subs(N, k) > 2 for k in range(1, 50))
print("PASS f_n Lipschitz 2n, pointwise limit x^2, gap 2+1/N^2 at distance 1/N")
