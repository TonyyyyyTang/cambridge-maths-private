"""Checks: Poisson MLE, CLT interval coverage, Gamma posterior, predictive P(X=0)."""
import numpy as np
import sympy as sp

th, k, lam, a = sp.symbols('theta k lambda a', positive=True)
n, S = sp.symbols('n S', positive=True)
l = -n*th + S*sp.log(th)
assert sp.simplify(sp.diff(l, th).subs(th, S/n)) == 0
assert sp.simplify(sp.diff(l, th, 2) + S/th**2) == 0          # strictly concave for S > 0

# posterior / predictive for concrete values by exact integration
for kk, ll, nn, ss in [(2, 3, 4, 5), (1, 1, 3, 0), (sp.Rational(3, 2), 2, 5, 7)]:
    w = th**(kk - 1 + ss)*sp.exp(-(ll + nn)*th)
    Zc = sp.integrate(w, (th, 0, sp.oo))
    assert sp.simplify(Zc - sp.gamma(kk + ss)/sp.Integer(ll + nn)**(kk + ss)) == 0
    mean = sp.simplify(sp.integrate(th*w, (th, 0, sp.oo))/Zc)
    assert sp.simplify(mean - sp.Rational(1, ll + nn)*(kk + ss)) == 0
    p0 = sp.simplify(sp.integrate(sp.exp(-th)*w, (th, 0, sp.oo))/Zc)
    assert abs(sp.N(p0 - sp.Rational(ll + nn, ll + nn + 1)**(kk + ss))) < 1e-12

# coverage of xbar +- z sqrt(xbar/n) and of the quadratic (score) interval
z = 1.959963984540054
rng = np.random.default_rng(2)
for t0 in (0.7, 3.0):
    nn = 2000
    xb = rng.poisson(nn*t0, 400000)/nn
    wald = abs(xb - t0) <= z*np.sqrt(xb/nn)
    lo = xb + z*z/(2*nn) - z*np.sqrt(xb/nn + z*z/(4*nn*nn))
    hi = xb + z*z/(2*nn) + z*np.sqrt(xb/nn + z*z/(4*nn*nn))
    score = (lo <= t0) & (t0 <= hi)
    assert (score == (abs(xb - t0) <= z*np.sqrt(t0/nn))).all()
    assert abs(wald.mean() - .95) < 5e-3 and abs(score.mean() - .95) < 5e-3
    assert abs(xb.mean() - t0) < 1e-3                          # unbiased
print("PASS: MLE, unbiasedness, 95% coverage, Gamma posterior mean and predictive zero probability all verified")
