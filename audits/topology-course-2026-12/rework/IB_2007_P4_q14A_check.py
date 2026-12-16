"""Audit check for IB/2007/P4/q14A (finite-model and numerical sanity checks; proofs are the content).
(a) For all topologies on 3-point and 2-point sets and all maps f: X -> Y, verify
    f continuous  <=>  f(cl A) subset cl f(A) for every A subset X,
    and that cl A (intersection of closed supersets) = {x : every open nbhd of x meets A}.
(b) Unit square [0,1]^2 (compact, Euclidean): the finite 1/n-nets F_n given by grid points with
    spacing 1/n (covering radius sqrt2/(2n) < 1/n) are such that every random point x has, for each
    eps, a point of S = union F_n within eps.
"""
from itertools import product, combinations, chain
import random, math

def powerset(s):
    s = list(s)
    return [frozenset(c) for c in chain.from_iterable(combinations(s, r) for r in range(len(s) + 1))]

def topologies(n):
    pts = frozenset(range(n))
    subs = [p for p in powerset(pts) if p and p != pts]
    res = []
    for k in range(len(subs) + 1):
        for extra in combinations(subs, k):
            T = set(extra) | {frozenset(), pts}
            if all(a | b in T and a & b in T for a in T for b in T):
                res.append(frozenset(T))
    return res

def cl(A, X, T):
    out = X
    for U in T:
        if A <= X - U:
            out = out & (X - U)
    return out

T = {3: topologies(3), 2: topologies(2)}
assert len(T[3]) == 29 and len(T[2]) == 4
n_cases = n_cont = 0
for nX in (2, 3):
    X = frozenset(range(nX))
    for tx in T[nX]:
        for A in powerset(X):
            c = cl(A, X, tx)
            assert c == frozenset(x for x in X if all(U & A for U in tx if x in U))
    for nY in (2, 3):
        Y = frozenset(range(nY))
        for tx in T[nX]:
            for ty in T[nY]:
                for vals in product(range(nY), repeat=nX):
                    f = dict(enumerate(vals))
                    img = lambda S: frozenset(f[x] for x in S)
                    pre = lambda S: frozenset(x for x in X if f[x] in S)
                    cont = all(pre(V) in tx for V in ty)
                    cond = all(img(cl(A, X, tx)) <= cl(img(A), Y, ty) for A in powerset(X))
                    assert cont == cond
                    n_cases += 1; n_cont += cont
print("(a) maps checked:", n_cases, "continuous:", n_cont)

random.seed(20261216)
for _ in range(2000):
    x = (random.random(), random.random())
    n = random.randint(1, 60)
    # nearest grid point of spacing 1/n
    g = (round(x[0] * n) / n, round(x[1] * n) / n)
    d = math.dist(x, g)
    assert d <= math.sqrt(2) / (2 * n) + 1e-12 and d < 1 / n
print("(b) 1/n-net check passed on 2000 random points")
print("PASS")
