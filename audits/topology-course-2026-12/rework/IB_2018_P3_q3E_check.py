"""Audit check for IB/2018/P3/q3E (Claude Opus 5.5 fresh auditor).
Exhaustive test on all topologies on sets of size <= 4: K_x := union of all
connected subspaces containing x is connected, contains every connected
subspace through x, and the K_x partition X (agree with connected components
computed independently as classes of the 'same clopen sets' relation)."""
from itertools import combinations

def subsets(s):
    s = list(s)
    return [frozenset(c) for k in range(len(s)+1) for c in combinations(s, k)]

def topologies(n):
    X = frozenset(range(n))
    cand = [s for s in subsets(X) if s and s != X]
    for k in range(len(cand)+1):
        for fam in combinations(cand, k):
            T = set(fam) | {frozenset(), X}
            if all(a | b in T and a & b in T for a in T for b in T):
                yield X, T

def connected(S, T):
    opens = {U & S for U in T}
    return not any(A and A != S and (S - A) in opens for A in opens)

counts = {}
for n in range(1, 5):
    c = 0
    for X, T in topologies(n):
        c += 1
        conn = [S for S in subsets(X) if S and connected(S, T)]
        K = {x: frozenset().union(*[S for S in conn if x in S]) for x in X}
        for x in X:
            assert x in K[x] and connected(K[x], T)
            assert all(S <= K[x] for S in conn if x in S)
        for x in X:
            for y in X:
                assert K[x] == K[y] or not (K[x] & K[y])
        # independent: x ~ y iff no clopen set separates them (finite case = components)
        clopen = [U for U in T if (X - U) in T]
        for x in X:
            for y in X:
                same = all((x in U) == (y in U) for U in clopen)
                assert same == (y in K[x])
    counts[n] = c
print("topologies checked per n:", counts, "(OEIS A000798: 1, 4, 29, 355)")
print("all assertions passed")
