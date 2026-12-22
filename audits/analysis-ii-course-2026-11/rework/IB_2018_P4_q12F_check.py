"""Checks for the blind rework of IB/2018/P4/q12F."""
import random
from fractions import Fraction as F
import sympy as sp
random.seed(20184)
d = lambda x, y: abs(1 / x - 1 / y)
x, y = sp.symbols('x y', positive=True)
assert sp.simplify((x - y) - x * y * (1 / y - 1 / x)) == 0       # |x-y| = xy d(x,y)
for _ in range(5000):
    a, b, c = (F(random.randint(1, 10**4), 10**4) for _ in range(3))
    assert d(a, b) == d(b, a) and (d(a, b) == 0) == (a == b)
    assert d(a, c) <= d(a, b) + d(b, c)
    assert abs(a - b) <= d(a, b)                                 # d-ball inside Euclidean ball
    eps = F(random.randint(1, 500), 100)
    delta = min(a / 2, eps * a * a / 2)                          # explicit delta for the other inclusion
    z = a + delta * F(random.randint(-999, 999), 1000)
    if 0 < z <= 1:
        assert d(a, z) < eps
# 1/n: Euclidean-Cauchy without limit in I, but not d-Cauchy
assert all(d(F(1, n), F(1, n + 1)) == 1 for n in range(1, 200))
# contraction on R: f(t)=lam t + c, fixed point c/(1-lam), a priori estimate
lam, c, t0 = F(2, 3), F(5), F(-4)
fp = c / (1 - lam); f = lambda t: lam * t + c
assert f(fp) == fp
t, step = t0, abs(f(t0) - t0)
for n in range(60):
    assert abs(t - fp) <= lam**n * step / (1 - lam)
    t = f(t)
# final deduction: with r=d(f(a),a), d(a_n,a)<r/2 for n>=l gives f(a_m) != a_n for all m,n>=l
for _ in range(200):
    a = F(random.randint(-50, 50), 3)
    if a == fp: continue
    r = abs(f(a) - a); sg = random.choice([1, -1])
    seq = [a + sg * F(1, k) for k in range(1, 400)]
    l = next((i for i in range(len(seq)) if all(abs(s - a) < r / 2 for s in seq[i:])), None)
    if l is None: continue
    tail = set(seq[l:])
    assert all(f(s) not in tail for s in seq[l:])
print("PASS IB/2018/P4/q12F: metric 1/x-1/y inequalities, contraction estimate, final deduction samples")
