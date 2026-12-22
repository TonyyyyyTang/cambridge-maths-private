"""Logistic location: cdf, monotone likelihood ratio, cut-off, power, optimality."""
import numpy as np, sympy as sp
from scipy import integrate, stats

x, th, al, y = sp.symbols('x theta alpha y', real=True)
f = sp.exp(x-th)/(1+sp.exp(x-th))**2
F = sp.exp(x-th)/(1+sp.exp(x-th))
assert sp.simplify(sp.diff(F, x) - f) == 0
# d/dx log{f(x|theta)/f(x|0)} = 2(F0 - F_theta)
llr = -th + 2*sp.log(1+sp.exp(x)) - 2*sp.log(1+sp.exp(x-th))
for xv, tv in [(0.3, 1.0), (-2.1, 0.4), (4.0, 2.5)]:
    v = {x: xv, th: tv}
    assert abs(float((sp.log(f/f.subs(th, 0)) - llr).subs(v).evalf())) < 1e-10
    assert abs(float((sp.diff(llr, x) - 2*(F.subs(th, 0)-F)).subs(v).evalf())) < 1e-10
# closed forms in alpha: e^c=(1-alpha)/alpha
A = sp.symbols('A', positive=True); ec = (1-A)/A
k = sp.exp(-1)*((1+ec)/(1+ec*sp.exp(-1)))**2
assert sp.simplify(k - sp.E/(1+(sp.E-1)*A)**2) == 0
assert sp.simplify(1/(1+ec*sp.exp(-1)) - sp.E*A/(1+(sp.E-1)*A)) == 0

pdf = lambda t, h: stats.logistic.pdf(t-h)
sf = lambda t, h: stats.logistic.sf(t-h)
g = np.linspace(-15, 25, 4001)
for a in (0.01, 0.05, 0.3, 0.5, 0.9):
    c = np.log((1-a)/a)
    assert abs(integrate.quad(pdf, c, 60, args=(0,))[0] - a) < 1e-8
    K = np.e/(1+(np.e-1)*a)**2
    r = pdf(g, 1)/pdf(g, 0)
    assert np.all((r > K)[abs(g-c) > 1e-6] == (g > c)[abs(g-c) > 1e-6])
    ths = np.linspace(-8, 8, 321); W = sf(c, ths)
    assert np.allclose(W, a*np.exp(ths)/(1-a+a*np.exp(ths)))
    assert np.all(np.diff(W) > 0) and W[ths <= 1e-12].max() <= a+1e-12
    for t in (0.1, 1, 3):
        assert np.all(np.diff(np.log(pdf(g, t)/pdf(g, 0))) > -1e-12)
        w = sf(c, t)
        for d in np.linspace(0, a, 11):                      # two-sided competitors
            lo, hi = stats.logistic.ppf(d), stats.logistic.isf(a-d) if a > d else np.inf
            assert stats.logistic.cdf(lo-t) + sf(hi, t) <= w + 1e-12
        # random randomised competitors on a grid, scaled to size <= alpha
        rng = np.random.default_rng(3)
        edges = np.linspace(-20, 30, 201)
        p0 = np.diff(stats.logistic.cdf(edges)); pt = np.diff(stats.logistic.cdf(edges-t))
        for _ in range(200):
            phi = rng.random(200)**rng.uniform(0.2, 6); phi *= min(1, a/(phi@p0))
            assert phi@pt <= w + 1e-9
print("PASS: MLR, cut-off log((1-alpha)/alpha), size, power and UMP optimality verified")
