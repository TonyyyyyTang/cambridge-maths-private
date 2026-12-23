"""Blind audit checks for IB/2013/P4/q2G: class sizes and centres of explicit p-groups."""
from itertools import product


def closure(gens, mul, e):
    G, todo = {e}, [e]
    while todo:
        a = todo.pop()
        for g in gens:
            b = mul(a, g)
            if b not in G:
                G.add(b)
                todo.append(b)
    return sorted(G)


def is_power(n, p):
    while n % p == 0:
        n //= p
    return n == 1


def report(name, p, G, mul, e):
    inv = {a: b for a in G for b in G if mul(a, b) == e}
    seen, sizes = set(), []
    for a in G:
        if a in seen:
            continue
        cl = {mul(mul(g, a), inv[g]) for g in G}
        cent = [g for g in G if mul(g, a) == mul(a, g)]
        assert len(cl) * len(cent) == len(G)   # orbit-stabiliser
        assert is_power(len(cl), p)
        assert (len(cl) == 1) == (len(cent) == len(G))
        seen |= cl
        sizes.append(len(cl))
    Z = [a for a in G if all(mul(a, g) == mul(g, a) for g in G)]
    assert sizes.count(1) == len(Z)
    assert sum(sizes) == len(G)
    print(f"{name}: |G|={len(G)}, class sizes={sorted(sizes)}, |Z|={len(Z)}")
    return len(Z), sizes


def perm(a, b):
    return tuple(a[i] for i in b)


# D8 and D16 as permutations
for n in (4, 8):
    r = tuple((i + 1) % n for i in range(n))
    s = tuple((-i) % n for i in range(n))
    e = tuple(range(n))
    z, _ = report(f"D{2*n}", 2, closure([r, s], perm, e), perm, e)
    assert z >= 2 and z % 2 == 0

# Heisenberg groups mod p, order p^3
for p in (2, 3, 5):
    def hm(a, b, p=p):
        return ((a[0]+b[0]) % p, (a[1]+b[1]) % p, (a[2]+b[2]+a[0]*b[1]) % p)
    G = list(product(range(p), repeat=3))
    z, _ = report(f"Heis({p})", p, G, hm, (0, 0, 0))
    assert z == p

# cyclic group of order p: boundary case, all classes are singletons
for p in (2, 7):
    z, s = report(f"C{p}", p, list(range(p)), lambda a, b, p=p: (a+b) % p, 0)
    assert z == p and set(s) == {1}

# Hypothesis needed: S3 is not a p-group, centre trivial and a class of size 3 and one of size 2
S3 = closure([(1, 2, 0), (1, 0, 2)], perm, (0, 1, 2))
Z = [a for a in S3 if all(perm(a, g) == perm(g, a) for g in S3)]
assert len(S3) == 6 and len(Z) == 1
print("S3 (not a p-group): trivial centre, so the hypothesis is used")
print("ALL CHECKS PASSED")
