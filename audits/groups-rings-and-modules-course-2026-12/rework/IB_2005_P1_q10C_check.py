"""Auditor's check for IB/2005/P1/q10C."""
from math import factorial
from itertools import combinations, permutations

mul = lambda a, b: tuple(a[i] for i in b)
def inv(a):
    r = [0]*len(a)
    for i, v in enumerate(a): r[v] = i
    return tuple(r)
def gen(gs, n):
    e = tuple(range(n)); S = {e}; fr = [e]
    while fr:
        fr2 = []
        for a in fr:
            for g in gs:
                b = mul(a, g)
                if b not in S: S.add(b); fr2.append(b)
        fr = fr2
    return frozenset(S)
def normal(K, G): return all(mul(mul(g, k), inv(g)) in K for g in G for k in K)
def order(g):
    e = tuple(range(len(g))); k = 1; h = g
    while h != e: h = mul(h, g); k += 1
    return k

# Part 1: every 2-generated subgroup of S4 (this is every subgroup of S4)
G = frozenset(permutations(range(4)))
subs = {gen(p, 4) for p in combinations(G, 2)} | {gen([g], 4) for g in G}
for H in subs:
    cos = {frozenset(mul(g, h) for h in H) for g in G}
    K = {g for g in G if all(frozenset(mul(g, a) for a in C) == C for C in cos)}
    n = len(G)//len(H)
    assert len(cos) == n and K <= H and normal(K, G) and factorial(n) % (len(G)//len(K)) == 0
print("coset-action kernel verified for", len(subs), "subgroups of S4")

# Part 2: Z_q : Z_p as affine maps t -> a t + b mod q, a^p = 1, and the cyclic group Z_pq
cnt = 0
for p, q in [(2,3),(2,5),(2,7),(3,7),(2,11),(5,11),(3,13),(3,5),(5,7)]:
    groups = [gen([tuple((i+1) % (p*q) for i in range(p*q))], p*q)]
    if (q-1) % p == 0:
        A = [a for a in range(1, q) if pow(a, p, q) == 1]
        groups.append(frozenset(tuple((a*t+b) % q for t in range(q)) for a in A for b in range(q)))
    for G in groups:
        assert len(G) == p*q
        deg = len(next(iter(G)))
        for g in G:
            if order(g) == q:
                assert normal(gen([g], deg), G); cnt += 1
    assert factorial(p) % q != 0
print("<g> normal for", cnt, "elements of order q across the listed groups of order pq")
# p<q is needed: a subgroup of order 2 in S3 is not normal
S3 = frozenset(permutations(range(3)))
print("p<q needed: order-2 subgroup of S3 normal?", normal(gen([(1,0,2)], 3), S3))
print("ALL OK")
