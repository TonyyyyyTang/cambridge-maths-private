"""Auditor check: Smith form and direct invariants of M = Z^3/<2m3-2m2, 4m2>."""
from itertools import product
from math import gcd
from sympy import Matrix, ZZ
from sympy.matrices.normalforms import smith_normal_form

A = Matrix([[0, -2, 2], [0, 4, 0]])
S = smith_normal_form(A, domain=ZZ)
print("Smith form", S.tolist())
# determinantal divisors, computed directly
d1 = 0
for v in A:
    d1 = gcd(d1, int(v))
d2 = 0
for c in ((0, 1), (0, 2), (1, 2)):
    d2 = gcd(d2, int(A[:, list(c)].det()))
print("invariant factors", d1, d2 // d1, "free rank", 3 - A.rank())
assert (d1, d2 // d1, 3 - A.rank()) == (2, 4, 1)
# explicit map m1->(1,0,0), n=m3-m2->(0,1,0), m2->(0,0,1) in Z+Z/2+Z/4
f = lambda a, b, c: (a, c % 2, (b + c) % 4)
def in_relations(a, b, c):   # (a,b,c)=s(0,-2,2)+t(0,4,0)
    return a == 0 and c % 2 == 0 and (b + c) % 4 == 0
for v in product(range(-9, 10), repeat=3):
    assert (f(*v) == (0, 0, 0)) == in_relations(*v)
print("kernel of explicit map = relation module on box [-9,9]^3: ok")
# Hom(M, Z/n) counts agree with Z+Z/2+Z/4 and distinguish Z+Z/8 and Z+(Z/2)^3
for n in range(1, 25):
    h = sum(1 for x in product(range(n), repeat=3)
            if (2*x[2]-2*x[1]) % n == 0 and 4*x[1] % n == 0)
    assert h == n*gcd(2, n)*gcd(4, n)
print("|Hom(M,Z/n)| = n gcd(2,n) gcd(4,n), n<25: ok")
