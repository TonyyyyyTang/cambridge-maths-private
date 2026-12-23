"""Auditor's check for IB/2025/P3/q10E."""
import random
from functools import reduce
from math import gcd
from sympy import symbols, Poly, factor_list, expand, I, QQ, rem

x, y = symbols("x y")
F = x**3*y**3 + x**3*y + x**2*y**2 + 1 - x - y - y**2
co = Poly(F, y).all_coeffs()[::-1]      # coefficients of y^0..y^3 in C[x]
print("coefficients in y:", [c.factor() for c in co])
assert all(rem(c, x - 1, x) == 0 for c in co[:3])
assert rem(co[3], x - 1, x) != 0
assert rem(co[0], (x - 1)**2, x) != 0
assert expand(F.subs(x, 1)) == y**3
print("Eisenstein hypotheses at x-1 hold; F(1,y) = y^3")
print("factors over Q:", len(factor_list(F)[1]), " over Q(i):", len(factor_list(F, extension=I)[1]))
assert len(factor_list(F)[1]) == 1 and len(factor_list(F, extension=I)[1]) == 1

random.seed(1)
def mul(a, b):
    r = [0]*(len(a)+len(b)-1)
    for i, u in enumerate(a):
        for j, v in enumerate(b):
            r[i+j] += u*v
    return r
c = lambda a: reduce(gcd, a, 0)
for _ in range(20000):
    a = [random.randint(-12, 12)*random.choice([1, 2, 3, 6]) for _ in range(random.randint(1, 5))]
    b = [random.randint(-12, 12)*random.choice([1, 2, 3, 6]) for _ in range(random.randint(1, 5))]
    assert c(mul(a, b)) == c(a)*c(b)
print("c(fg)=c(f)c(g) on 20000 random integer pairs, zero polynomials included")

n = 0
for a0 in range(-8, 9):
    for a1 in range(-8, 9):
        for a2 in range(-8, 9):
            for r in range(-8, 9):
                for s in range(2, 9):
                    if gcd(r, s) == 1:
                        assert r**3 + a2*r*r*s + a1*r*s*s + a0*s**3 != 0
                        n += 1
print("no non-integral rational root of a monic integer cubic in", n, "cases")
print("ALL OK")
