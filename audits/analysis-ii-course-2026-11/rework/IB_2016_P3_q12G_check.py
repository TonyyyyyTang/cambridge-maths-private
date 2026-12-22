"""Blind audit checks for IB/2016/P3/q12G (the counterexample and an extension example)."""
import random
from fractions import Fraction
import sympy as sp

# (b) sqrt on [0,1]: |sqrt(x)-sqrt(0)|/|x-0| = 1/sqrt(x) is unbounded
x, K = sp.symbols('x K', positive=True)
assert sp.simplify(sp.sqrt(x)/x - 1/sp.sqrt(x)) == 0
assert sp.limit(1/sp.sqrt(x), x, 0, '+') == sp.oo
x0 = 1/(K + 1)**2                       # beats a proposed constant K, and lies in (0,1)
assert sp.simplify(sp.sqrt(x0) - K*x0 - 1/(K + 1)**2) == 0
# ... but is uniformly continuous: |sqrt x - sqrt y|^2 <= |x-y|
#     identity for x>=y: (x-y) - (sqrt x - sqrt y)^2 = 2 sqrt y (sqrt x - sqrt y) >= 0
a, b = sp.symbols('a b', nonnegative=True)
assert sp.expand((a**2 - b**2) - (a - b)**2 - 2*b*(a - b)) == 0
random.seed(1)
for _ in range(20000):
    u, v = random.random(), random.random()
    assert (u**.5 - v**.5)**2 <= abs(u - v) + 1e-12

# (c) g = square on Y = Q cap [0,1] (|g(p)-g(q)| <= 2|p-q|), extended at 1/sqrt2:
#     two different rational sequences give the same limit 1/2
t = sp.sqrt(2)/2
lim = []
for shift in (0, 1):
    vals = []
    for k in (5, 10, 20):
        y = Fraction(int(sp.floor(t*10**k)) + shift, 10**k)
        vals.append(y*y)
        assert abs(y*y - Fraction(1, 2)) <= Fraction(2, 10**k)
    lim.append(vals[-1])
assert abs(lim[0] - lim[1]) <= Fraction(4, 10**20)
# hypothesis is needed: g = 1/(y-t) is continuous on Y but unbounded near t
assert sp.limit(1/(x - t), x, t, '+') == sp.oo
print("PASS IB/2016/P3/q12G: sqrt on [0,1] uniformly continuous, not Lipschitz; extension example consistent")
