"""Audit check, IB/2014/P3/q11E: exhaustive test over R=Z/n of
basis <=> unique expression <=> generates freely, plus the two counterexamples."""
from itertools import product, combinations
from math import gcd

def comb(rs, S, mods):
    return tuple(sum(r*s[j] for r, s in zip(rs, S)) % mods[j] for j in range(len(mods)))

cases = bases = 0
for n in (2, 3, 4, 6):
    divs = [d for d in range(1, n+1) if n % d == 0]
    for a, b in product(divs, divs):
        M = list(product(range(a), range(b)))
        for k in (0, 1, 2):
            for S in combinations(M, k):
                coeffs = list(product(range(n), repeat=k))
                vals = [comb(c, S, (a, b)) for c in coeffs]
                spans = set(vals) == set(M)
                rel = [c for c, v in zip(coeffs, vals) if v == (0, 0)]
                indep = rel == [(0,)*k]
                basis = spans and indep
                unique = all(vals.count(m) == 1 for m in M)
                # When S spans, Phi extends iff every relation among S also holds
                # among the images.  Test all cyclic targets N=Z/d, d|n (the
                # target R=Z/n is included).
                ext = all(sum(c*y for c, y in zip(r, ys)) % d == 0
                          for d in divs for ys in product(range(d), repeat=k) for r in rel)
                free = spans and ext
                assert basis == unique == free, (n, a, b, S)
                cases += 1; bases += basis
print("equivalences: cases", cases, "of which bases", bases)

# (i) {2,3} in Z: spans, dependent, no proper subset spans
assert 3-2 == 1 and 3*2-2*3 == 0 and gcd(2, 3) == 1 and 2 != 1 and 3 != 1
# (ii) {2} in Z: any b != 2 is dependent with 2, via b*2 - 2*b = 0
assert all(b*2 - 2*b == 0 for b in range(-50, 51)) and 1 % 2 != 0
print("counterexamples (i) {2,3} and (ii) {2} in Z: OK")
