"""Audit check for IB/2017/P4/q13E (finite-model sanity checks; the proofs are the real content).
1. All topologies on 3- and 2-point sets are enumerated.
2. For every pair of topologies, every map f: X -> Y and every open W of X:
   V := Y \\ f(X \\ W) equals {y : f^{-1}(y) subset W} and f^{-1}(V) subset W  (pure set identity).
   If moreover f is a closed map, V is open.
3. (a) image of a closed set under a continuous map: for finite spaces everything is compact,
   so instead check the identity f^{-1}(W) n Z covers Z <=> W covers f(Z) used in (a).
"""
from itertools import product, combinations, chain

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

T3, T2 = topologies(3), topologies(2)
assert len(T3) == 29 and len(T2) == 4, (len(T3), len(T2))
cases = closed_cases = 0
for nX, TX in [(3, T3), (2, T2)]:
    for nY, TY in [(3, T3), (2, T2)]:
        X, Y = frozenset(range(nX)), frozenset(range(nY))
        for tx in TX:
            for ty in TY:
                closedY = {Y - U for U in ty}
                for vals in product(range(nY), repeat=nX):
                    f = dict(enumerate(vals))
                    img = lambda S: frozenset(f[x] for x in S)
                    pre = lambda S: frozenset(x for x in X if f[x] in S)
                    is_closed_map = all(img(X - U) in closedY for U in tx)
                    for W in tx:
                        V = Y - img(X - W)
                        assert V == frozenset(y for y in Y if pre({y}) <= W)
                        assert pre(V) <= W
                        if is_closed_map:
                            assert V in ty
                            closed_cases += 1
                        cases += 1
                    for Z in powerset(X):
                        for Wy in powerset(Y):
                            assert ((pre(Wy) & Z) == Z) == (img(Z) <= Wy)
print("set-identity cases checked:", cases, "; with f closed (V open):", closed_cases)
print("PASS")
