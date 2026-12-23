"""Blind audit check for IB/2023/P1/q9E: exact integer arithmetic."""
from itertools import product
from math import gcd
import random
import sympy as sp
random.seed(1)

# (i)=>(iv) for R=Z: run the inductive construction and compare lattices.
def ext(a, b):
    r0, s0, t0, r1, s1, t1 = a, 1, 0, b, 0, 1
    while r1:
        q = r0//r1; r0, s0, t0, r1, s1, t1 = r1, s1, t1, r0-q*r1, s0-q*s1, t0-q*t1
    return r0, s0, t0
def small_gens(G, n):
    """gens G of M<=Z^n -> at most n gens: lift generator of last coordinate ideal, recurse on kernel."""
    G = [list(g) for g in G]; out = []
    for c in reversed(range(n)):
        p = [0]*n
        rest = []
        for g in G:
            if g[c] == 0: rest.append(g); continue
            if p[c] == 0: p = g; continue
            d, s, t = ext(p[c], g[c]); u, v = p[c]//d, g[c]//d
            new = [s*x+t*y for x, y in zip(p, g)]
            rest.append([u*y-v*x for x, y in zip(p, g)]); p = new
        if any(p): out.append(p)
        G = [g for g in rest if any(g)]
    assert not G
    return out
def invts(G, n):
    M = sp.Matrix(G); r = M.rank(); res = []
    from itertools import combinations
    for k in range(1, r+1):
        g = 0
        for I in combinations(range(M.rows), k):
            for J in combinations(range(n), k):
                g = gcd(g, int(M.extract(list(I), list(J)).det()))
        res.append(abs(g))
    return r, res
for _ in range(25):
    n = random.choice([2, 3])
    G = [[random.randint(-6, 6) for _ in range(n)] for _ in range(n+2)]
    H = small_gens(G, n)
    assert len(H) <= n
    # H is made from G by integer operations; equal rank and determinantal gcds => same lattice
    assert invts(G, n) == invts(H, n)
print("25 random submodules of Z^n: <= n generators, same lattice")

# (i)=>(iii) for R=Z: Z p1/q + ... + Z pk/q = Z (gcd p)/q
for _ in range(200):
    fr = [sp.Rational(random.randint(-20, 20), random.randint(1, 20)) for _ in range(3)]
    q = sp.ilcm(*[f.q for f in fr]); g = sp.igcd(*[int(f*q) for f in fr]); e = sp.Rational(g, q)
    assert (e == 0 and not any(fr)) or all((f/e).is_integer for f in fr)
print("200 finitely generated Z-submodules of Q are cyclic")

# Example Z[s], s^2=-3, I=(2,1+s)
N = lambda p: p[0]**2+3*p[1]**2
R = range(-6, 7)
print("norm 1:", [p for p in product(R, R) if N(p) == 1], " norm 2:", [p for p in product(R, R) if N(p) == 2],
      " norm 4:", [p for p in product(R, R) if N(p) == 4])
def divides(d, z):
    n = N(d); x = z[0]*d[0]+3*z[1]*d[1]; y = z[1]*d[0]-z[0]*d[1]
    return x % n == 0 and y % n == 0
cd = [d for d in product(R, R) if d != (0, 0) and divides(d, (2, 0)) and divides(d, (1, 1))]
print("common divisors of 2 and 1+s:", cd)
assert set(cd) == {(1, 0), (-1, 0)}
gens = [(2, 0), (0, 2), (1, 1), (-3, 1)]      # 2, 2s, 1+s, s(1+s)
assert all((x+y) % 2 == 0 for x, y in gens)    # so 1 is not in I
idx = 0
for i in range(4):
    for j in range(i): idx = gcd(idx, gens[i][0]*gens[j][1]-gens[i][1]*gens[j][0])
print("index of I:", idx); assert idx == 2
print("ALL PASSED")
