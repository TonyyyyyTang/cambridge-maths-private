import numpy as np, sympy as sp
from scipy.stats import norm
from scipy.optimize import brentq, linprog
P = norm.cdf
# (a)(ii) size and power
for al in (0.01, 0.05, 0.4):
    c = norm.ppf(1-al)
    for n in (1, 4, 25):
        pw = lambda m: 1-P(c-np.sqrt(n)*m)
        ms = np.linspace(-3, 3, 601)
        assert np.all(np.diff(pw(ms)) >= 0) and abs(pw(0)-al) < 1e-12
# (b)(ii) likelihood ratio of N(0,1) to the equal mixture of N(+-m0,1)
x, m = sp.symbols('x m', positive=True)
f = lambda k: sp.exp(-(x-k)**2/2)
assert sp.simplify((f(0)/((f(m)+f(-m))/2)-sp.exp(m**2/2)/sp.cosh(m*x)).rewrite(sp.exp)) == 0
for m0 in (0.3, 1.0, 2.5):
    for al in (0.02, 0.05, 0.5, 0.9):
        b = lambda z, mu: P(z-mu)-P(-z-mu)
        z = brentq(lambda z: b(z, m0)-al, 1e-12, 30)
        ms = np.linspace(m0, m0+6, 2001)
        assert np.all(np.diff(b(z, ms)) < 1e-15) and np.allclose(b(z, -ms), b(z, ms))
        assert b(z, m0+1e-6) < al+1e-12 and abs(b(z, m0+1e-9)-al) < 1e-8
        # brute force: best discretised randomised test under null constraints at many |mu|>=m0
        e = np.linspace(-9, 9, 361); cell = lambda mu: np.diff(P(e-mu))
        mus = [s*(m0+d) for s in (-1, 1) for d in (0, 0.1, 0.5, 1, 2, 4)]
        r = linprog(-cell(0), A_ub=np.array([cell(k) for k in mus]), b_ub=[al]*len(mus), bounds=(0, 1), method='highs')
        assert r.status == 0
        assert -r.fun <= b(z, 0)+1e-7 and -r.fun > b(z, 0)-5e-3
print('PASS one-sided z test size/power; LR = exp(mu0^2/2)/cosh(mu0 x); size alpha; LP optimum matches [-z,z] power')
