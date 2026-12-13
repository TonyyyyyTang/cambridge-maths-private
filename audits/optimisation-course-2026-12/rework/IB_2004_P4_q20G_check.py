"""Audit check for IB/2004/P4/q20G (fresh auditor, Claude Opus 5.5)."""
import random
import sympy as sp

t, lam, c, n = sp.symbols('t lambda c n', positive=True)

# 1. Lagrangian term g(t) = t^c - lam t: stationary point and multiplier.
g = t**c - lam*t
tstar = sp.solve(sp.Eq(sp.diff(g, t), 0), t)
print("stationary t* of t^c - lam t:", tstar)
lam_n = c*n**(1-c)
ts = sp.simplify((c/lam_n)**(1/(1-c)))
print("t* with lam = c n^(1-c):", sp.simplify(sp.powsimp(sp.expand_power_base(ts, force=True), force=True)))
for cv in [sp.Rational(1, 3), sp.Rational(1, 2), sp.Rational(9, 10)]:
    for nv in [2, 3, 7]:
        val = (cv/(cv*sp.Integer(nv)**(1-cv)))**(1/(1-cv))
        assert sp.nsimplify(sp.N(val, 50)) == sp.Rational(1, nv), (cv, nv, val)
print("t* = 1/n verified exactly for sample (c,n)")
# second derivative negative => strict concavity
print("g''(t) =", sp.simplify(sp.diff(g, t, 2)))

# 2. t^c >= t on [0,1], equality only at 0,1 (numerical scan)
for cv in [0.1, 0.5, 0.9]:
    for k in range(1, 1000):
        x = k/1000
        assert x**cv > x
print("t^c > t on (0,1) verified on grid")

# 3. Random points of the simplex: 1 <= f <= n^(1-c)
random.seed(20261213)
worst = []
for trial in range(20000):
    nv = random.randint(1, 8)
    cv = random.uniform(0.01, 0.99)
    w = [random.random()**random.choice([1, 5, 20]) for _ in range(nv)]
    s = sum(w)
    x = [wi/s for wi in w]
    f = sum(xi**cv for xi in x)
    assert 1 - 1e-12 <= f <= nv**(1-cv) + 1e-12, (nv, cv, x, f)
print("20000 random simplex points: 1 <= f <= n^(1-c) holds")
# values at the claimed extremisers
for nv in [2, 3, 5]:
    cv = sp.Rational(1, 2)
    print(f"n={nv}, c=1/2: f(e_1) =", sum([1**cv] + [0]*(nv-1)),
          ", f(1/n,...,1/n) =", sp.simplify(nv*sp.Rational(1, nv)**cv), "= n^(1-c) =", sp.simplify(sp.Integer(nv)**(1-cv)))
