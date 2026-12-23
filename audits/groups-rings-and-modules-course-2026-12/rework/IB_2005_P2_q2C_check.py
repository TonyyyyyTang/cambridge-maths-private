"""Exhaustive check on S3, D8 (in S4) and A4: conjugation gives a homomorphism G -> Aut(G)."""
from itertools import permutations

def mul(a, b):  # a after b
    return tuple(a[b[i]] for i in range(len(b)))

def inv(a):
    r = [0] * len(a)
    for i, x in enumerate(a):
        r[x] = i
    return tuple(r)

def gen(gens):
    e = tuple(range(len(gens[0])))
    S, todo = {e}, [e]
    while todo:
        x = todo.pop()
        for g in gens:
            y = mul(g, x)
            if y not in S:
                S.add(y); todo.append(y)
    return sorted(S)

groups = {"S3": gen([(1, 0, 2), (1, 2, 0)]),
          "D8": gen([(1, 2, 3, 0), (0, 3, 2, 1)]),
          "A4": gen([(1, 2, 0, 3), (0, 2, 3, 1)])}
for name, G in groups.items():
    psi = {h: {g: mul(mul(h, g), inv(h)) for g in G} for h in G}
    for h in G:
        f = psi[h]
        assert sorted(f.values()) == G                                   # bijective
        assert all(f[mul(a, b)] == mul(f[a], f[b]) for a in G for b in G)  # homomorphism
        k = psi[inv(h)]
        assert all(k[f[g]] == g == f[k[g]] for g in G)                    # stated inverse
    for h in G:
        for k in G:
            assert all(psi[mul(h, k)][g] == psi[h][psi[k][g]] for g in G)
    # the opposite convention g -> h^-1 g h is a homomorphism only when G/Z(G) is abelian (true for D8)
    anti = {h: psi[inv(h)] for h in G}
    bad = any(anti[mul(h, k)][g] != anti[h][anti[k][g]] for h in G for k in G for g in G)
    print(name, "order", len(G), "distinct inner automorphisms",
          len({tuple(sorted(p.items())) for p in psi.values()}), "ok; opposite convention fails:", bad)
