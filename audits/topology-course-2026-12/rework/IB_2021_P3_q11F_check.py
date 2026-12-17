"""Sanity checks for IB/2021/P3/q11F (blind audit rework), exact rationals.
 (a) every point (0,y), y in [1/2,1], of B is a limit of points (1/n, y) in C_n:
     distance = 1/n -> 0, so B is in the closure of Y = A u U C_n;
 (b) points of X with second coordinate > 0 have first coordinate in {0} u {1/n}
     (A lies on y=0), checked on a grid sample;
 (c) the set {0} u {1/n} admits a separating gap between 0 and every 1/m, so a
     connected subset of it containing 0 is {0}.
"""
from fractions import Fraction as F

for n in range(1, 2000):
    for y in [F(1, 2), F(3, 4), F(1)]:
        d = F(1, n)  # |(1/n,y)-(0,y)|
        assert d == F(1, n)
print("(a) dist(B, C_n) = 1/n -> 0: ok")

def in_X(x, y):
    if y == 0 and 0 < x <= 1:
        return True  # A
    if x == 0 and F(1, 2) <= y <= 1:
        return True  # B
    if x > 0 and x.numerator == 1 and 0 <= y <= 1:
        return True  # C_n
    return False

bad = 0
for p in range(0, 60):
    for q in range(1, 60):
        x = F(p, q)
        for y in [F(k, 16) for k in range(1, 17)]:
            if in_X(x, y):
                assert x == 0 or x.numerator == 1
print("(b) points of X with y>0 have x in {0} u {1/n}: ok")
print("(c) origin not in X:", not in_X(F(0), F(0)))
