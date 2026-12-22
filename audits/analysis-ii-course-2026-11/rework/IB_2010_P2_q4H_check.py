"""Exact checks for the 3-adic metric question (finite tests supplement the proof)."""
from fractions import Fraction as F
from itertools import product

def v3(q):
    assert q != 0
    a, b, n = q.numerator, q.denominator, 0
    while a % 3 == 0: a //= 3; n += 1
    while b % 3 == 0: b //= 3; n -= 1
    assert a % 3 and b % 3 and F(3)**n * F(a, b) == q
    return n

def d3(x, y):
    return F(0) if x == y else F(3)**(-v3(x - y))

pts = sorted({F(a, b) for a in range(-10, 11) for b in (1, 2, 3, 5, 9)})
D = {(x, y): d3(x, y) for x, y in product(pts, pts)}
for x, y in D:
    assert D[x, y] == D[y, x] and (D[x, y] == 0) == (x == y) and D[x, y] >= 0
strict = 0
for x, y, z in product(pts, pts, pts):
    m = max(D[x, y], D[y, z])
    assert D[x, z] <= m <= D[x, y] + D[y, z]
    strict += D[x, z] < m
    if D[x, y] != D[y, z]:
        assert D[x, z] == m
assert strict > 0
for n in range(60):
    assert d3(F(3)**n, F(0)) == F(1, 3**n)
    assert d3(F(1, 3**n), F(0)) == 3**n
    for a in (F(0), F(5, 7), F(-2, 9)):   # failure of continuity at other points too
        assert d3(a + F(1, 3**n), a) == 3**n >= 1 and abs(a + F(1, 3**n) - a) == F(1, 3**n)
        assert d3(a + 3**n, a) == F(1, 3**n) and abs(a + 3**n - a) == 3**n >= 1
print(f"PASS: metric axioms and ultrametric inequality exact on {len(pts)} rationals; 3^n, 3^-n distances exact for n<60")
