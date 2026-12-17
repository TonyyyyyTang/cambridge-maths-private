"""Sanity checks for IB/2012/P3/q3F (blind audit rework).
X = {0} u {1/n : n >= 1}. Claims checked with exact rationals:
 (1) each 1/n is isolated: the open interval (1/(n+1), 1/(n-1)) (or (1/2, 2) for n=1)
     meets X only in {1/n};
 (2) between any two distinct points a<b of X there is a point c not in X
     (we use c = (a + next point of X above a)/2), so no subset with two points is connected;
 (3) every neighbourhood (-eps, eps) of 0 contains infinitely many points of X
     (0 is not isolated, but this does not affect components).
"""
from fractions import Fraction as F

N = 400
pts = [F(0)] + [F(1, n) for n in range(1, N + 1)]
inX = lambda q: q == 0 or (q > 0 and q.numerator == 1 and q.denominator >= 1)

# (1)
for n in range(1, N):
    lo = F(1, n + 1)
    hi = F(2) if n == 1 else F(1, n - 1)
    inside = [p for p in pts if lo < p < hi]
    assert inside == [F(1, n)], (n, inside)
print("(1) each 1/n (n<%d) isolated in X: ok" % N)

# (2)
srt = sorted(pts)
for i in range(1, len(srt) - 1):
    a, nxt = srt[i], srt[i + 1]
    c = (a + nxt) / 2
    assert not inX(c) and a < c < nxt
# a = 0: next point above 0 is arbitrarily small, but any b = 1/m > 0 has 1/(m+1) < b
for m in range(1, N):
    c = (F(1, m + 1) + F(1, m)) / 2
    assert not inX(c) and 0 < c < F(1, m)
print("(2) gap point not in X exists between any two points: ok")

# (3)
for k in range(1, 50):
    eps = F(1, k)
    cnt = sum(1 for p in pts if 0 < p < eps)
    assert cnt >= N - k
print("(3) 0 is an accumulation point of X: ok")
print("components: all singletons")
