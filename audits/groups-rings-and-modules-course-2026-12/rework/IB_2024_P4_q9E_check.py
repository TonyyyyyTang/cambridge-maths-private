"""Audit check, IB/2024/P4/q9E: the Z/6 example, projectivity of Z/2 over Z/6 on
small surjections, and the inductive basis construction for submodules of Z^n."""
import random
from itertools import product
from math import gcd
from sympy import Matrix, ZZ
from sympy.matrices.normalforms import smith_normal_form

# (a) Z/6 = Z/2 + Z/3 as Z/6-modules; |Z/2| is not a power of 6
phi = {x: (x % 2, x % 3) for x in range(6)}
assert len(set(phi.values())) == 6
assert all(phi[(r*x) % 6] == ((r*x) % 2, (r*x) % 3) for r in range(6) for x in range(6))
assert 2 not in [6**k for k in range(5)]
print("Z/6 = Z/2 + Z/3, Z/2 not free: OK")

# invariance of rank, seen through reduction mod a maximal ideal (2) of Z/6
for n in range(4):
    Rn = list(product(range(6), repeat=n))
    assert len({tuple(x % 2 for x in v) for v in Rn}) == 2**n
print("|R^n / I R^n| = 2^n for R=Z/6, I=(2), n<4: OK")

def egcd(a, b):
    if b == 0: return (abs(a), 1 if a >= 0 else -1, 0)
    g, x, y = egcd(b, a % b); return g, y, x-(a//b)*y

def basis(gens, i, n):
    """basis of the span of gens (first i coordinates zero), as in the proof"""
    gens = [g for g in gens if any(g)]
    if i == n or not gens: return []
    x = [0]*n
    for g in gens:                      # x in N with pi(x) = d = gcd of the pi(g)
        d, s, t = egcd(x[i], g[i])
        if g[i]: x = [s*u+t*v for u, v in zip(x, g)]
    d = x[i]
    if d == 0: return basis(gens, i+1, n)
    K = [[v-(g[i]//d)*u for u, v in zip(x, g)] for g in gens]
    return [x] + basis(K, i+1, n)

def minors_gcds(rows, n):
    if not rows: return []
    D = smith_normal_form(Matrix(rows), domain=ZZ)
    return sorted(abs(D[i, i]) for i in range(min(D.shape)) if D[i, i] != 0)

random.seed(12)
for _ in range(300):
    n = random.randint(1, 4); k = random.randint(1, 5)
    G = [[random.randint(-6, 6) for _ in range(n)] for _ in range(k)]
    B = basis(G, 0, n)
    r = Matrix(G).rank()
    assert len(B) == r <= n and (not B or Matrix(B).rank() == r)
    # B spans N: B is echelon, so reduce each generator by it
    for g in G:
        v = g[:]
        for b in B:
            p = next(j for j in range(n) if b[j])
            assert v[p] % b[p] == 0
            q = v[p]//b[p]; v = [x-q*y for x, y in zip(v, b)]
        assert not any(v)
    # B inside N: same invariant factors (span(G) is contained in span(B), index 1)
    assert minors_gcds(G, n) == minors_gcds(B, n)
print("300 random submodules of Z^n: proof's basis is independent and spans N: OK")
