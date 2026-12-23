"""Enumerate the Sylow 3-subgroups of S_5 and check the Sylow theorems on them."""
from itertools import permutations

S5 = list(permutations(range(5)))
e = tuple(range(5))
mul = lambda a, b: tuple(a[b[i]] for i in range(5))
def inv(a):
    r = [0]*5
    for i, x in enumerate(a):
        r[x] = i
    return tuple(r)

assert len(S5) == 120 and 120 % 3 == 0 and 120 % 9 != 0
order3 = [g for g in S5 if g != e and mul(g, mul(g, g)) == e]
subs = {frozenset((e, g, mul(g, g))) for g in order3}
P = frozenset((e, (1, 2, 0, 3, 4), (2, 0, 1, 3, 4)))
assert P in subs
conj = lambda g, H: frozenset(mul(mul(g, h), inv(g)) for h in H)
orbit = {conj(g, P) for g in S5}
N = [g for g in S5 if conj(g, P) == P]
print("elements of order 3:", len(order3))
print("Sylow 3-subgroups:", len(subs))
print("single conjugacy class:", orbit == subs)
print("normaliser order:", len(N), "index:", 120 // len(N))
assert len(order3) == 20 and len(subs) == 10 and orbit == subs and len(N) == 12
assert 10 % 3 == 1 and 40 % 10 == 0
assert all(set(g[:3]) == {0, 1, 2} for g in N)
print("ok")
