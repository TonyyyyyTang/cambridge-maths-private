"""Rao-Blackwellisation of 1{X1=1} for geometric data (failures before success)."""
from fractions import Fraction as F
from itertools import product
from math import comb

def g(t, n):
    return F(0) if t == 0 else F(t*(n - 1), (t + n - 1)*(t + n - 2))

# Direct enumeration: given T=t all compositions are equally likely (factor p^n q^t).
for n in range(2, 6):
    for t in range(0, 9):
        pts = [v for v in product(range(t + 1), repeat=n) if sum(v) == t]
        assert len(pts) == comb(t + n - 1, n - 1)
        assert F(sum(v[0] == 1 for v in pts), len(pts)) == g(t, n)

# Unbiasedness and strict variance reduction, exact partial sums with a rigorous tail bound.
for n in (2, 3, 5, 10):
    for p in (F(1, 5), F(1, 2), F(9, 10)):
        q = 1 - p; theta = p*q
        M = 250
        pm = [comb(t + n - 1, n - 1)*p**n*q**t for t in range(M)]
        tail = 1 - sum(pm)
        assert 0 <= tail < F(1, 10**9)
        m1 = sum(g(t, n)*w for t, w in enumerate(pm))
        m2 = sum(g(t, n)**2*w for t, w in enumerate(pm))
        assert m1 <= theta <= m1 + tail            # 0 <= g <= 1
        var_hi = m2 + tail - theta**2
        assert var_hi < theta*(1 - theta)          # Var of the indicator
# n = 1: T = X1, so conditioning returns the original estimator (no strict improvement).
print("PASS E[1{X1=1}|T=t]=(n-1)t/((t+n-1)(t+n-2)) (0 at t=0); unbiased; variance strictly smaller for n>=2")
