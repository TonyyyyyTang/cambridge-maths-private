"""Auditor's brute-force checks for IB/2024/P1/q9E (own code, plain permutations)."""
from itertools import permutations, combinations

def mul(a, b): return tuple(a[i] for i in b)
def inv(a):
    r = [0]*len(a)
    for i, j in enumerate(a): r[j] = i
    return tuple(r)
def cyc(n, *cs):
    r = list(range(n))
    for c in cs:
        for i in range(len(c)): r[c[i]-1] = c[(i+1) % len(c)]-1
    return tuple(r)
def gen(gs, n):
    e = tuple(range(n)); S = {e}; fr = [e]
    while fr:
        new = []
        for s in fr:
            for g in gs:
                t = mul(s, g)
                if t not in S: S.add(t); new.append(t)
        fr = new
    return frozenset(S)
def sgn(p):
    s = 1; seen = set()
    for i in range(len(p)):
        L = 0
        while i not in seen: seen.add(i); i = p[i]; L += 1
        if L and L % 2 == 0: s = -s
    return s
def order(g):
    e = tuple(range(len(g))); k = 1; h = g
    while h != e: h = mul(h, g); k += 1
    return k
def conj(g, H): gi = inv(g); return frozenset(mul(mul(g, h), gi) for h in H)
def ppart(m, p):
    q = 1
    while m % (q*p) == 0: q *= p
    return q
def sylows(G, p, n):
    """grow a p-subgroup through its normaliser, then return all conjugates"""
    target = ppart(len(G), p); Q = gen([], n)
    while len(Q) < target:
        for g in G:
            if g not in Q and ppart(order(g), p) == order(g) and conj(g, Q) == Q:
                Q = gen(list(Q)+[g], n); break
        else: raise AssertionError
    assert len(Q) == target
    return {conj(g, Q) for g in G}

# (a)
S3, S4 = (frozenset(permutations(range(n))) for n in (3, 4))
A5 = frozenset(p for p in permutations(range(5)) if sgn(p) == 1)
assert sylows(S3, 2, 3) == {gen([cyc(3, t)], 3) for t in [(1,2),(1,3),(2,3)]}
assert sylows(S3, 3, 3) == {gen([cyc(3, (1,2,3))], 3)}
D = {gen([cyc(4,(1,2,3,4)), cyc(4,(1,3))],4), gen([cyc(4,(1,3,2,4)), cyc(4,(1,2))],4),
     gen([cyc(4,(1,2,4,3)), cyc(4,(1,4))],4)}
assert len(D) == 3 and all(len(d) == 8 for d in D) and sylows(S4, 2, 4) == D
V = {frozenset([tuple(range(5)), cyc(5,(a,b),(c,d)), cyc(5,(a,c),(b,d)), cyc(5,(a,d),(b,c))])
     for a,b,c,d in combinations(range(1,6), 4)}
assert len(V) == 5 and sylows(A5, 2, 5) == V
print("(a) S3: 3 of order 2, 1 of order 3; S4: 3 copies of D8; A5: 5 copies of V4: ok")

# (b): test every H and every involution x
def test_b(name, G, n):
    squares = gen([mul(g, g) for g in G], n)      # an index-2 subgroup contains all squares
    has2 = squares != G
    P = next(iter(sylows(G, 2, n)))
    Hs = {K for a in P for b in P for K in [gen([a, b], n)] if 2*len(K) == len(P)}
    invols = [g for g in G if order(g) == 2]
    good = True
    for H in Hs:
        cos = {}; reps = []
        for g in G:
            if g not in cos:
                for h in H: cos[mul(g, h)] = len(reps)
                reps.append(g)
        assert len(reps) % 4 == 2
        for x in invols:
            pi = tuple(cos[mul(x, r)] for r in reps)
            fix = any(pi[i] == i for i in range(len(pi)))
            isconj = any(mul(mul(inv(g), x), g) in H for g in G)
            assert fix == isconj
            good &= (sgn(pi) == 1 and fix)
    print(f"(b) {name}: |G|={len(G)} index-2 subgroup? {has2}; #H={len(Hs)} #x={len(invols)}; conclusion holds: {good}")
    return has2, good

A4 = frozenset(p for p in S4 if sgn(p) == 1)
A6 = frozenset(p for p in permutations(range(6)) if sgn(p) == 1)
L7 = gen([cyc(7,(1,2,3,4,5,6,7)), cyc(7,(2,3),(4,7))], 7)
if len(L7) != 168: L7 = gen([cyc(7,(1,2,3,4,5,6,7)), cyc(7,(1,2),(3,6))], 7)
assert len(L7) == 168
# SL(2,3) acting on the 8 nonzero vectors of F_3^2
vec = [(a,b) for a in range(3) for b in range(3) if (a,b) != (0,0)]
act = lambda m: tuple(vec.index(((m[0]*v[0]+m[1]*v[1])%3, (m[2]*v[0]+m[3]*v[1])%3)) for v in vec)
SL = gen([act((1,1,0,1)), act((1,0,1,1))], 8); assert len(SL) == 24
for nm, G, n in [("A4",A4,4),("A5",A5,5),("A6",A6,6),("GL(3,2)",L7,7),("SL(2,3)",SL,8)]:
    assert test_b(nm, G, n) == (False, True)
for nm, G, n in [("S3 (control)",S3,3),("S4 (control)",S4,4)]:
    assert test_b(nm, G, n) == (True, False)
print("all checks passed")
