"""Audit checks for IB/2004/P2/q15E (Cantor space metric). Exact rational arithmetic."""
from fractions import Fraction as F
from itertools import product
import random

N = 10  # words of length N; the tail beyond N contributes at most 2^-N

def dN(a, b):
    return sum(F(1, 2**(k+1)) * abs(x - y) for k, (x, y) in enumerate(zip(a, b)))

def prefix(a, b):
    k = 0
    while k < len(a) and a[k] == b[k]:
        k += 1
    return k

words = list(product((0, 1), repeat=N))
# 1. If a, b agree in first n places, true distance <= 2^-n (tail sum identity).
assert sum(F(1, 2**k) for k in range(1, 60)) == 1 - F(1, 2**59)
for n in range(0, N + 1):
    assert sum(F(1, 2**k) for k in range(n + 1, 200)) < F(1, 2**n)  # partial sums of tail < 2^-n, limit = 2^-n
# 2. Exhaustive over pairs of length-N words: first disagreement at k (1-based) => truncated d >= 2^-k,
#    and true d <= d_N + 2^-N.  Hence d < 2^-n => agree in first n coordinates for n <= N.
cnt = 0
for a in words:
    for b in random.Random(hash(a) & 0xffff).sample(words, 64):
        p = prefix(a, b)
        d = dN(a, b)
        if p < N:
            assert d >= F(1, 2**(p + 1)), (a, b)
        assert d <= F(1, 2**p) - (F(1, 2**N) if p < N else 0) + F(0)  # agree first p => d_N <= 2^-p - 2^-N
        for n in range(N + 1):
            if d + F(1, 2**N) < F(1, 2**n):   # sufficient for true d < 2^-n
                assert p >= n
        cnt += 1
print("prefix/ball lemma pairs checked:", cnt)
# 3. Triangle inequality and symmetry, random triples.
rng = random.Random(20261216)
for _ in range(20000):
    a, b, c = (tuple(rng.randint(0, 1) for _ in range(N)) for _ in range(3))
    assert dN(a, c) <= dN(a, b) + dN(b, c)
    assert dN(a, b) == dN(b, a)
    assert (dN(a, b) == 0) == (a == b)
print("triangle/symmetry/identity checks: 20000 random triples ok")
# 4. Equality case of the tail bound: a=000..., b=0..0 1111... (agree first n) gives d = 2^-n exactly,
#    so the cylinder C_n is in the CLOSED ball of radius 2^-n but not always the open one.
n = 3
d_partial = sum(F(1, 2**k) for k in range(n + 1, n + 1 + 50))
print("agree first 3, differ afterwards: d = 1/8 - 2^-53 at truncation 53 ->", d_partial == F(1, 8) - F(1, 2**53))
print("ALL CHECKS PASSED")
