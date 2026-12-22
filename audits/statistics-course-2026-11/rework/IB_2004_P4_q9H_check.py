"""Check LSE, null distribution of the t statistic, and the t/F/GLRT identities."""
import numpy as np, sympy as sp
from scipy import stats, integrate

# symbolic LSE (n=4)
b = sp.symbols('b', real=True)
x = sp.symbols('x1:5', real=True); y = sp.symbols('y1:5', real=True)
S = sum((yi-b*xi)**2 for xi, yi in zip(x, y))
sxx = sum(xi**2 for xi in x); sxy = sum(xi*yi for xi, yi in zip(x, y)); syy = sum(yi**2 for yi in y)
bh = sxy/sxx
assert sp.simplify(sp.diff(S, b).subs(b, bh)) == 0
assert sp.simplify(sp.diff(S, b, 2) - 2*sxx) == 0
assert sp.simplify(S - S.subs(b, bh) - sxx*(b-bh)**2) == 0       # completed square
assert sp.simplify(S.subs(b, bh) - (syy - sxy**2/sxx)) == 0      # RSS

# simulation: null law t_{n-1}, power from the noncentral t, independence
rng = np.random.default_rng(20261222)
xv = np.array([0.0, -1.0, 2.0, 0.5, 3.0]); n = len(xv); sig = 1.7; N = 400000
def tstat(beta):
    Y = beta*xv + sig*rng.standard_normal((N, n))
    bhat = Y@xv/(xv@xv); R = ((Y-bhat[:, None]*xv)**2).sum(1)
    T = bhat*np.sqrt(xv@xv)/np.sqrt(R/(n-1))
    lam = ((Y**2).sum(1)/R)**(n/2)                    # generalised likelihood ratio
    assert np.allclose(lam, (1+T**2/(n-1))**(n/2))
    return bhat, R, T
bhat, R, T = tstat(0.0)
assert abs(bhat.var() - sig**2/(xv@xv)) < 0.01*sig**2/(xv@xv)
assert abs(R.mean()/sig**2 - (n-1)) < 0.02 and abs((R/sig**2).var() - 2*(n-1)) < 0.12
assert abs(np.corrcoef(bhat**2, R)[0, 1]) < 0.01
assert stats.kstest(T, stats.t(n-1).cdf).statistic < 0.004
for a in (0.1, 0.05, 0.01):
    crit = stats.t.ppf(1-a/2, n-1)
    assert abs(np.mean(abs(T) > crit) - a) < 5*np.sqrt(a*(1-a)/N)
    assert abs(crit**2 - stats.f.ppf(1-a, 1, n-1)) < 1e-8
_, _, T1 = tstat(0.6)
nc = 0.6*np.sqrt(xv@xv)/sig; crit = stats.t.ppf(0.975, n-1)
pw = 1 - stats.nct.cdf(crit, n-1, nc) + stats.nct.cdf(-crit, n-1, nc)
assert pw > 0.05 and abs(np.mean(abs(T1) > crit) - pw) < 0.004
print("PASS: LSE, RSS, t_{n-1} null law, size, GLRT/F equivalence and power verified")
