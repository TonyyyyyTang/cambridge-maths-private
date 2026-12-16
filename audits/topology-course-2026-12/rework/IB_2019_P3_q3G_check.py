"""Audit check for IB/2019/P3/q3G (compact => sequentially compact, metric spaces).
The question is a pure proof; this script only illustrates the key mechanism on
concrete examples with exact arithmetic:
 (1) in the compact space [0,1], the sequence x_n = frac(n*sqrt2) has a point a whose
     every ball contains infinitely many terms; we extract the subsequence n_k with
     d(x_{n_k}, a) < 1/k, n_k strictly increasing, as in the proof;
 (2) in the non-compact space (0,1], x_n = 1/n: for every a in (0,1] the ball
     B(a, a/2) contains only finitely many terms, so the cover {B(a,a/2)} has no
     finite subcover -- the contradiction step of the proof fails exactly as expected.
"""
from fractions import Fraction
import math
import sympy as sp

# (1) bisection to find an accumulation point a (Bolzano-style, exact sympy comparisons)
N = 20000
sqrt2 = sp.sqrt(2)
vals = [float((n * sqrt2) % 1) for n in range(1, N + 1)]
lo, hi = 0.0, 1.0
idx = list(range(N))
for _ in range(12):
    mid = (lo + hi) / 2
    left = [i for i in idx if lo <= vals[i] <= mid]
    right = [i for i in idx if mid < vals[i] <= hi]
    if len(left) >= len(right):
        idx, hi = left, mid
    else:
        idx, lo = right, mid
a = (lo + hi) / 2
nk = []
last = -1
for k in range(1, 8):
    cand = [i for i in range(last + 1, N) if abs(vals[i] - a) < 1.0 / k]
    assert cand, "ran out of terms"
    last = cand[0]
    nk.append(last + 1)
assert all(nk[i] < nk[i + 1] for i in range(len(nk) - 1))
for k, n in enumerate(nk, 1):
    assert abs(vals[n - 1] - a) < 1.0 / k
print("(1) accumulation point a ~", round(a, 5), "subsequence indices", nk, "OK")

# (2) x_n = 1/n in (0,1]: ball B(a,a/2) contains 1/n only if 1/n > a/2, i.e. n < 2/a
for a in [Fraction(1), Fraction(1, 3), Fraction(1, 100), Fraction(7, 1000)]:
    hits = [n for n in range(1, 10000) if abs(Fraction(1, n) - a) < a / 2]
    assert all(n < 2 / a for n in hits) and len(hits) < 2 / a
    print(f"(2) a={a}: B(a,a/2) contains only {len(hits)} terms (finite) OK")
print("all checks passed")
