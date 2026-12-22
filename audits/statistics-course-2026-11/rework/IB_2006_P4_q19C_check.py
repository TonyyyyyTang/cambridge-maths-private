"""Two-sample t test: null law t_{m+n-2}, size 1/100, monotone power."""
import numpy as np
import sympy as sp
from scipy import integrate, stats

# Exact algebra: Helmert matrix splits sum of squares into mean part and S_XX.
for m in (2, 3, 5):
    H = sp.zeros(m, m)
    for j in range(m):
        H[0, j] = 1/sp.sqrt(m)
    for i in range(1, m):
        for j in range(i):
            H[i, j] = 1/sp.sqrt(i*(i + 1))
        H[i, i] = -i/sp.sqrt(i*(i + 1))
    assert sp.simplify(H*H.T - sp.eye(m)) == sp.zeros(m, m)
    X = sp.Matrix(sp.symbols(f'x1:{m+1}', real=True))
    Z = H*X
    xb = sum(X)/m
    assert sp.simplify(sum(Z[i]**2 for i in range(1, m)) - sum((v - xb)**2 for v in X)) == 0

# N(0,1)/sqrt(chi2_k/k) tail, by conditioning on chi2_k, equals the t_k tail.
def tail(t, k, delta=0.0):
    f = lambda v: stats.norm.sf(t*np.sqrt(v/k) - delta)*stats.chi2.pdf(v, k)
    return integrate.quad(f, 0, k, limit=200)[0] + integrate.quad(f, k, np.inf, limit=200)[0]
for m, n in ((2, 2), (4, 7), (10, 12)):
    k = m + n - 2
    crit = stats.t.isf(0.01, k)
    assert abs(tail(crit, k) - 0.01) < 1e-7
    p = [tail(crit, k, d) for d in (-1, 0, 0.5, 1, 2, 4)]
    assert all(b > a for a, b in zip(p, p[1:]))

# Simulation of T from raw data under H0 with arbitrary mean and variance.
rng = np.random.default_rng(20061)
m, n, N = 4, 7, 400000
X = rng.normal(3.7, 2.3, (N, m)); Y = rng.normal(3.7, 2.3, (N, n))
sxx = X.var(axis=1)*m; syy = Y.var(axis=1)*n
T = (X.mean(1) - Y.mean(1))/np.sqrt((1/m + 1/n)*(sxx + syy)/(m + n - 2))
assert stats.kstest(T, stats.t(m + n - 2).cdf).pvalue > 1e-3
rate = np.mean(T > stats.t.isf(0.01, m + n - 2))
assert abs(rate - 0.01) < 5*np.sqrt(0.01*0.99/N)
t0 = stats.ttest_ind(X[0], Y[0], equal_var=True).statistic
assert abs(t0 - T[0]) < 1e-10
print(f"PASS T ~ t_(m+n-2) under H0; simulated size {rate:.5f} for alpha=0.01; power increasing in mu_X-mu_Y")
