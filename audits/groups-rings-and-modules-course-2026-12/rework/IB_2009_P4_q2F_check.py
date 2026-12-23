"""Auditor's checks for IB/2009/P4/q2F (examples supplementing the proof)."""
from math import gcd
# M = Z + Z/12.  Subgroups of M <-> subgroups L of Z^2 containing (0,12):
# L = <(0,d)> or L = <(a,b),(0,d)>, with d | 12, a>=1, 0<=b<d.
divs = [d for d in range(1, 13) if 12 % d == 0]
subs = [(0, 0, d) for d in divs] + [(a, b, d) for a in range(1, 9) for d in divs for b in range(d)]
def inL(L, v):
    a, b, d = L
    x, y = v
    if a == 0:
        return x == 0 and y % d == 0
    return x % a == 0 and (y - (x // a) * b) % d == 0
box = [(x, y) for x in range(-9, 10) for y in range(12)]
def cond_a(L):   # every element of L (in the box) is torsion in M, i.e. first coordinate 0
    return all(v[0] == 0 for v in box if inL(L, v))
def cond_b(L):   # no v outside L with r v in L, 1<=r<=96 (exponent bound a*d<=96)
    return not any(not inL(L, v) and any(inL(L, (r*v[0], r*v[1])) for r in range(1, 97)) for v in box)
good = [L for L in subs if cond_a(L) and cond_b(L)]
print("submodules of Z+Z/12 tested:", len(subs), "satisfying (a),(b):", good)
assert good == [(0, 0, 1)]     # exactly 0 + Z/12
# Each condition alone does not determine N.
print("(a) only:", sum(map(cond_a, subs)), " (b) only:", sum(map(cond_b, subs)))
assert sum(map(cond_a, subs)) > 1 and sum(map(cond_b, subs)) > 1
# The domain hypothesis is needed: over Z/6 the torsion elements of Z/6 are not a submodule.
T = [m for m in range(6) if any(r * m % 6 == 0 for r in range(1, 6))]
print("torsion elements of Z/6 over Z/6:", T, "3-2 =", (3 - 2) % 6)
assert 2 in T and 3 in T and 1 not in T
