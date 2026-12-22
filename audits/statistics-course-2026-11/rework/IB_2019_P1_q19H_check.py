"""Exponential Neyman-Pearson test: region, size, power function, optimality."""
import numpy as np, sympy as sp
from scipy import stats
from math import factorial, exp

l0, l1, s, n_ = sp.symbols('l0 l1 s n', positive=True)
logLR = n_*sp.log(l1/l0) + (l0-l1)*s
assert sp.simplify(sp.diff(logLR, s) - (l0-l1)) == 0            # increasing iff l1<l0

def G(n, lam, t): return stats.gamma.cdf(t, n, scale=1/lam)
rng = np.random.default_rng(1222)
for n in (1, 2, 5, 12):
    for lam0 in (0.7, 2.0):
        for al in (0.01, 0.05, 0.3):
            g = stats.gamma.ppf(1-al, n)                         # Gamma(n,1) quantile
            c = g/(n*lam0)
            assert abs(c - stats.chi2.ppf(1-al, 2*n)/(2*n*lam0)) < 1e-9
            assert abs(1-G(n, lam0, n*c) - al) < 1e-10           # size
            lams = np.linspace(0.02, 2*lam0, 200)
            W = 1-G(n, lams, n*c)
            assert np.all(np.diff(W) < 1e-13) and np.all(W[lams < lam0] > al)
            assert np.allclose(W, 1-stats.gamma.cdf(lams*g/lam0, n), atol=1e-11)
            for lam, w in zip(lams[::40], W[::40]):
                u = lam*n*c
                assert abs(exp(-u)*sum(u**j/factorial(j) for j in range(n)) - w) < 1e-10
            # competitors of the same size based on S: other intervals, never more powerful
            for d in np.linspace(0, al, 9):
                lo, hi = stats.gamma.ppf(d, n)/lam0, stats.gamma.ppf(1-(al-d), n)/lam0
                Wc = G(n, lams, lo) + 1-G(n, lams, hi)
                assert np.all(Wc[lams < lam0] <= W[lams < lam0] + 1e-10)
# Monte Carlo at a point, plus a competitor based on max X_i
n, lam0, lam1, al, N = 5, 2.0, 1.2, 0.05, 400000
c = stats.gamma.ppf(1-al, n)/(n*lam0)
X0 = rng.exponential(1/lam0, (N, n)); X1 = rng.exponential(1/lam1, (N, n))
assert abs(np.mean(X0.mean(1) > c) - al) < 0.002
p1 = 1-G(n, lam1, n*c); assert abs(np.mean(X1.mean(1) > c) - p1) < 0.004
m = -np.log(1-(1-al)**(1/n))/lam0                                # size alpha for max
assert 1-(1-np.exp(-lam1*m))**n < p1
print("PASS: critical region, size, power function and optimality against competitors verified")
