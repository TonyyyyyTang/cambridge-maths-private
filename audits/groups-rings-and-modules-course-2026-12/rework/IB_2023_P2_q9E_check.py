"""Auditor checks for IB/2023/P2/q9E (written blind): model G=GL_3(F_2) on the 7 nonzero vectors."""
from itertools import product, combinations
from collections import Counter

V = [v for v in product(range(2), repeat=3) if any(v)]
idx = {v: i for i, v in enumerate(V)}
G = set()
for cols in product(V, repeat=3):
    img = [tuple(sum(v[k]*cols[k][r] for k in range(3)) % 2 for r in range(3)) for v in V]
    if len(set(img)) == 7 and all(any(w) for w in img):
        G.add(tuple(idx[w] for w in img))
e = tuple(range(7))
mul = lambda a, b: tuple(a[b[i]] for i in range(7))
def inv(a):
    r = [0]*7
    for i, x in enumerate(a): r[x] = i
    return tuple(r)
def order(a):
    n, b = 1, a
    while b != e: b, n = mul(b, a), n+1
    return n
def gen(gens):
    H, fr = {e}, [e]
    while fr:
        nf = []
        for h in fr:
            for g in gens:
                x = mul(h, g)
                if x not in H: H.add(x); nf.append(x)
        fr = nf
    return frozenset(H)

print("|G| =", len(G)); assert len(G) == 168
assert {g[0] for g in G} == set(range(7))
for x in range(7):
    S = [g for g in G if g[x] == x]
    c = Counter(order(g) for g in S)
    assert len(S) == 24 and c == Counter({1: 1, 2: 9, 3: 8, 4: 6})   # order statistics of S_4
    # action on its Sylow 3-subgroups is faithful => S = S_4
    syl = {gen([g]) for g in S if order(g) == 3}; assert len(syl) == 4
    assert sum(all(frozenset(mul(mul(g, h), inv(g)) for h in P) == P for P in syl) for g in S) == 1
for x, y in combinations(range(7), 2):
    S = [g for g in G if g[x] == x and g[y] == y]
    assert Counter(order(g) for g in S) == Counter({1: 1, 2: 3})      # C_2 x C_2
print("hypotheses (i),(ii), transitivity hold")

fix = lambda H: [x for x in range(7) if all(h[x] == x for h in H)]
s7 = {gen([g]) for g in G if order(g) == 7}
s3 = {gen([g]) for g in G if order(g) == 3}
s2 = set()
two = [g for g in G if order(g) in (2, 4)]
for a, b in combinations(two, 2):
    H = gen([a, b])
    if len(H) == 8: s2.add(H)
print("n_2,n_3,n_7 =", len(s2), len(s3), len(s7)); assert (len(s2), len(s3), len(s7)) == (21, 28, 8)
assert all(len(fix(H)) == 1 for H in s2 | s3)
print("each Sylow 2- and 3-subgroup fixes exactly one point")
print("elements of order 7, 3:", 6*len(s7), 2*len(s3))
# simplicity: normal closure of every non-identity element is G
for g in G - {e}:
    if len(gen(list({mul(mul(h, g), inv(h)) for h in G}))) != 168: raise SystemExit("not simple")
print("normal closure of every non-identity element is G: simple")
# candidate values
print("n_7 candidates", [d for d in (1,2,3,4,6,8,12,24) if d % 7 == 1])
print("multiples of 3 dividing 168 and >56:", [d for d in range(57, 169) if 168 % d == 0 and d % 3 == 0])
print("multiples of 7 dividing 168 and >48:", [d for d in range(49, 169) if 168 % d == 0 and d % 7 == 0])
print("ALL CHECKS PASSED")
