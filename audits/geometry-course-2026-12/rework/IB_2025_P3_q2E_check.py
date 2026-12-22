"""Blind audit check, IB/2025/P3/q2E: fixed-point count v. trace over an exact grid; finite order => elliptic."""
from collections import Counter
from fractions import Fraction as Q
from itertools import product
import sympy as sp

a, b, c, d = sp.symbols('a b c d')
assert sp.expand((d-a)**2+4*b*c-((a+d)**2-4) - 4*(b*c-a*d+1)) == 0
print("disc = (a+d)^2-4 when ad-bc=1: ok")

def fixed(a, b, c, d):
    """(number of fixed points in h, number on R u {inf}), found directly from the map."""
    if c != 0:
        D = (d-a)**2+4*b*c
        return (1, 0) if D < 0 else (0, 1) if D == 0 else (0, 2)
    if a == d: return (0, 1)          # translation, b != 0
    return (0, 2)
want = {(1, 0): 'elliptic', (0, 1): 'parabolic', (0, 2): 'hyperbolic'}
vals = sorted({Q(p, q) for p in range(-4, 5) for q in (1, 2, 3)})
cnt = Counter()
for a_, b_, c_ in product(vals, repeat=3):
    if a_ != 0: mats = [(a_, b_, c_, (1+b_*c_)/a_)]
    elif b_*c_ == -1: mats = [(a_, b_, c_, t) for t in vals]
    else: mats = []
    for m in mats:
        if m in ((1, 0, 0, 1), (-1, 0, 0, -1)): continue
        t = abs(m[0]+m[3]); kind = want[fixed(*m)]
        assert kind == ('elliptic' if t < 2 else 'parabolic' if t == 2 else 'hyperbolic')
        cnt[kind] += 1
        # no non-elliptic element has finite order (tested to n=12)
        P = m
        for n in range(2, 13):
            P = (P[0]*m[0]+P[1]*m[2], P[0]*m[1]+P[1]*m[3], P[2]*m[0]+P[3]*m[2], P[2]*m[1]+P[3]*m[3])
            if P == (1, 0, 0, 1):
                assert kind == 'elliptic' and n > 2; cnt['finite order'] += 1; break
print("grid counts:", dict(cnt))
I = sp.I
M = sp.Matrix([[0, -1], [1, 0]]); assert M**4 == sp.eye(2) and sp.simplify((0*I-1)/(I)-I) == 0
for n in range(3, 9):
    t = 2*sp.pi/n; R = sp.Matrix([[sp.cos(t), -sp.sin(t)], [sp.sin(t), sp.cos(t)]])
    assert max(abs(x) for x in (R**n-sp.eye(2)).evalf(30)) < 1e-20 and abs(R.trace().evalf()) < 2
print("rotations of order n=3..8 exist and are elliptic: ok")
print("ALL PASS")
