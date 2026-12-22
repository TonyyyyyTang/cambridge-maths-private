import sympy as sp
th, a, mu = sp.symbols('theta a mu', real=True)
tau = sp.symbols('tau', positive=True)
for n in (1, 2, 3, 5):
    x = sp.symbols(f'x1:{n+1}', real=True)
    S = sum(x)
    ll = -sp.Rational(1, 2)*sum((xi-th)**2 for xi in x)
    assert sp.solve(sp.diff(ll, th), th) == [sp.expand(S/n)] or sp.simplify(sp.solve(sp.diff(ll, th), th)[0]-S/n) == 0
    assert sp.diff(ll, th, 2) == -n
    B = (S + tau*mu)/(n+tau)
    # log posterior minus log N(B, 1/(n+tau)) must not depend on theta
    d = ll - tau*(th-mu)**2/2 + (n+tau)*(th-B)**2/2
    assert sp.simplify(sp.diff(sp.expand(d), th)) == 0
# direct numerical minimisation of the posterior expected loss for one data set
import numpy as np
from scipy.optimize import minimize_scalar
xs = np.array([0.3, 1.9, -0.4, 2.2]); m, t = -1.0, 2.5
g = np.linspace(-12, 12, 200001)
lp = -0.5*((xs[:, None]-g)**2).sum(0) - 0.5*t*(g-m)**2
w = np.exp(lp-lp.max()); w /= w.sum()
r = minimize_scalar(lambda c: (w*(g-c)**2).sum(), bounds=(-5, 5), method='bounded', options={'xatol': 1e-10})
B = (xs.sum()+t*m)/(len(xs)+t)
assert abs(r.x-B) < 1e-6 and abs(r.fun-1/(len(xs)+t)) < 1e-6
print('PASS MLE = Xbar; posterior N((n Xbar + tau mu)/(n+tau), 1/(n+tau)); loss minimised at posterior mean')
