import sympy as sp
import numpy as np
mu, a = sp.symbols('mu a', real=True); v = sp.symbols('v', positive=True)
for n in range(2, 6):
    X = sp.symbols(f'x1:{n+1}', real=True); xb = sum(X)/sp.Integer(n)
    S = sum((x-xb)**2 for x in X)
    l = -sp.Rational(n,2)*sp.log(2*sp.pi*v) - sum((x-mu)**2 for x in X)/(2*v)
    assert sp.simplify(sp.diff(l, mu).subs(mu, xb)) == 0
    assert sp.simplify(sp.diff(l, v).subs(mu, xb).subs(v, S/n)) == 0
    assert sp.expand(sum((x-mu)**2 for x in X) - S - n*(xb-mu)**2) == 0
    # exact expectations from E X = mu, E X^2 = mu^2+v, independence
    def Ex(p):
        t = 0
        for mon, co in sp.Poly(sp.expand(p), *X).terms():
            for e in mon: co *= {0: 1, 1: mu, 2: mu**2+v}[e]
            t += co
        return sp.expand(t)
    assert sp.expand(Ex(xb) - mu) == 0
    assert sp.expand(Ex(S/n) - sp.Rational(n-1, n)*v) == 0
s, t = sp.symbols('s t', positive=True); m = sp.symbols('m', positive=True)
h = -m/2*sp.log(v) - s/(2*v)
assert sp.simplify(sp.diff(h, v) - m/(2*v**2)*(s/m - v)) == 0   # global max sign
rng = np.random.default_rng(1); d = rng.normal(3, 2, 7)
L = lambda M, V: -3.5*np.log(2*np.pi*V) - ((d-M)**2).sum()/(2*V)
best = L(d.mean(), d.var())
assert all(L(d.mean()+rng.normal(0, 2), d.var()*np.exp(rng.normal(0, 1))) < best for _ in range(20000))
print("PASS: stationarity, global maximum, E mu_hat=mu, E sigma2_hat=(n-1)/n sigma^2 (n=2..5 exact)")
