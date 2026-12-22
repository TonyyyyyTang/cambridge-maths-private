"""Blind audit checks for IB/analysis-ii/sheet-2/q04."""
import numpy as np
import sympy as sp

x = sp.symbols('x', real=True)
n = sp.symbols('n', positive=True, integer=True)

# (a) delta(1)=0; x^n has gamma=1, delta=n, alpha=beta=n+1 (all sups at x=1)
assert sp.diff(sp.Integer(1), x) == 0
X = np.linspace(0, 1, 20001)
for k in range(1, 30):
    f, d = X**k, k*X**(k - 1)
    assert np.isclose(f.max(), 1) and np.isclose(d.max(), k)
    assert np.isclose((f + d).max(), k + 1)
# beta<=alpha<=2 beta, tested on random trigonometric sums
rng = np.random.default_rng(0)
for _ in range(500):
    c, p = rng.normal(size=6), rng.uniform(0, 7, 6)
    f = sum(c[j]*np.cos(j*X*3 + p[j]) for j in range(6))
    d = sum(-3*j*c[j]*np.sin(j*X*3 + p[j]) for j in range(6))
    al, be = abs(f).max() + abs(d).max(), (abs(f) + abs(d)).max()
    assert be <= al + 1e-12 and al <= 2*be + 1e-12

# (b) f_n = sin^2(2 pi n (x-1/4)) on [1/4,3/4], zero outside
h = sp.sin(2*sp.pi*n*(x - sp.Rational(1, 4)))**2
dh = sp.diff(h, x)
assert sp.simplify(dh - 2*sp.pi*n*sp.sin(4*sp.pi*n*(x - sp.Rational(1, 4)))) == 0
for e in (sp.Rational(1, 4), sp.Rational(3, 4)):          # C^1 gluing
    assert sp.simplify(h.subs(x, e)) == 0 and sp.simplify(dh.subs(x, e)) == 0
xg = sp.Rational(1, 4) + 1/(4*n)                          # gamma=1 attained in (1/4,1/2]
assert sp.simplify(h.subs(x, xg)) == 1
xd = sp.Rational(1, 4) + 1/(8*n)                          # delta=2 pi n attained
assert sp.simplify(dh.subs(x, xd) - 2*sp.pi*n) == 0

# delta<=beta<=alpha<=(3/2) delta on C^1_c, tested on random compactly supported functions
bump = np.where((X > .1) & (X < .9), np.sin(np.pi*(X - .1)/.8)**2, 0.)
dbump = np.where((X > .1) & (X < .9), np.pi/.8*np.sin(2*np.pi*(X - .1)/.8), 0.)
for _ in range(500):
    c, p = rng.normal(size=6), rng.uniform(0, 7, 6)
    u = sum(c[j]*np.cos(3*j*X + p[j]) for j in range(6))
    du = sum(-3*j*c[j]*np.sin(3*j*X + p[j]) for j in range(6))
    f, d = bump*u, dbump*u + bump*du
    al, be, de = abs(f).max() + abs(d).max(), (abs(f) + abs(d)).max(), abs(d).max()
    assert de <= be + 1e-12 and be <= al + 1e-12 and al <= 1.5*de*(1 + 1e-3)
print("PASS IB/analysis-ii/sheet-2/q04: (a) alpha,beta,gamma norms, only alpha~beta; (b) all norms, alpha~beta~delta, gamma apart")
