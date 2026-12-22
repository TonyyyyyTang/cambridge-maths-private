"""Exact checks for the blind rework of IB/2009/P1/q11E."""
from fractions import Fraction as F
from math import floor
import random
random.seed(20091)
def dist(t):
    r = t - floor(t)
    return min(r, 1 - r)
def f_dyadic(x, n):              # exact when 2^n x is an integer: terms k >= n vanish
    assert (2**n * x).denominator == 1
    return sum((F(1, 2**k) * dist(2**k * x) for k in range(1, n)), F(0))
def partial(x, N):
    return sum((F(1, 2**k) * dist(2**k * x) for k in range(1, N + 1)), F(0))
# spot values: f(1/2)=0, f(1/4)=1/4, f(1/3)=sum 2^-n/3=1/3
assert f_dyadic(F(1, 2), 1) == 0 and f_dyadic(F(1, 4), 2) == F(1, 4)
assert abs(partial(F(1, 3), 60) - F(1, 3)) <= F(1, 2**61)
pts = [F(0), F(1), F(-3), F(1, 2), F(5, 8), F(-7, 16), F(1, 3), F(-2, 7)]
pts += [F(random.randint(-10**12, 10**12), random.randint(1, 10**11)) for _ in range(60)]
for x in pts:
    prev = None
    for n in range(1, 41):
        u = F(floor(2**n * x), 2**n); v = u + F(1, 2**n)
        assert u <= x < v
        D = (f_dyadic(v, n) - f_dyadic(u, n)) / (v - u)
        assert D.denominator == 1 and (D - (n - 1)) % 2 == 0 and abs(D) <= n - 1
        for k in range(1, n):
            assert abs(dist(2**k * v) - dist(2**k * u)) == 2**k * (v - u)
        if prev is not None:
            assert abs(D - prev) == 1
        prev = D
# continuity bound |f(x)-f(y)| <= N|x-y| + 2^-N (partial sums to M=80, error 2^-81 each)
for _ in range(1500):
    x = F(random.randint(-10**9, 10**9), 10**8); y = x + F(random.randint(-10**6, 10**6), 10**random.randint(6, 12))
    d = abs(partial(x, 80) - partial(y, 80))
    for N in (1, 3, 8, 20):
        assert d <= N * abs(x - y) + F(1, 2**N) + F(1, 2**80)
# lemma: g(y)=y^2 at x: quotient = u+v, distance from 2x at most max(|u-x|,|v-x|)
for _ in range(300):
    x = F(random.randint(-99, 99), 7); a = F(random.randint(0, 9), 1000); b = F(random.randint(1, 9), 1000)
    q = ((x + b)**2 - (x - a)**2) / (a + b)
    assert abs(q - 2 * x) <= max(a, b)
print("PASS IB/2009/P1/q11E: dyadic quotients are integers of parity n-1, step +-1; continuity bound; lemma sample")
