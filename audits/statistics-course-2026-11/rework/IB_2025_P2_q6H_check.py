import math
import sympy as sp
import numpy as np
from scipy.integrate import quad
from scipy.optimize import minimize_scalar
th, x, m, lam = sp.symbols('theta x m lambda', positive=True)
marg = sp.gamma(m+1)*lam**m/sp.gamma(m)/(lam+x)**(m+1)
post = lam**m/sp.gamma(m)*th**(m-1)*sp.exp(-lam*th)*th*sp.exp(-th*x)/marg
claim = (lam+x)**(m+1)/sp.gamma(m+1)*th**m*sp.exp(-(lam+x)*th)
assert sp.simplify(post/claim) == 1
for M, Lm, X, r in [(2, 1.5, .7, 1.0), (.5, 1, 0.01, .95), (3.7, 2, 4, 1.9), (1, .3, 2, .05)]:
    b = Lm+X
    un = lambda t: t**(M-1)*math.exp(-Lm*t)*t*math.exp(-t*X)
    q = lambda f: quad(f, 0, 1, epsabs=1e-13, limit=400)[0] + quad(f, 1, np.inf, epsabs=1e-13, limit=400)[0]
    Z = q(un)
    mean = q(lambda t: t*un(t))/Z
    assert abs(mean - (M+1)/b) < 1e-7
    P = q(lambda t: math.exp((r-b)*t)*t**M)/Z; Q = q(lambda t: math.exp(-(r+b)*t)*t**M)/Z  # combined exponents avoid overflow
    assert abs(P/(b/(b-r))**(M+1)-1) < 1e-6 and abs(Q/(b/(b+r))**(M+1)-1) < 1e-6
    a = (M+1)/(2*r)*math.log((b+r)/(b-r))
    # directly minimise the numerically integrated posterior loss
    loss = lambda A: q(lambda t: .5*(math.exp((r-b)*t - r*A)+math.exp(-(r+b)*t + r*A))*t**M)/Z
    s = minimize_scalar(loss, bounds=(0, 4*a+5), method='bounded', options={'xatol': 1e-9})
    assert abs(s.x-a) < 1e-4, (s.x, a)
    assert abs(loss(a) - (b*b/(b*b-r*r))**((M+1)/2)) < 1e-6
    assert a > (M+1)/b
r, b = sp.symbols('r b', positive=True)
assert sp.simplify(sp.limit((m+1)/(2*r)*sp.log((b+r)/(b-r)), r, 0) - (m+1)/b) == 0
print("PASS: posterior Gamma(m+1,lambda+x), mean, mgf, cosh-loss minimiser verified")
