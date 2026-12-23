"""Auditor checks for IB/2014/P4/q11E (written blind)."""
from itertools import product, combinations

# (b) brute force in finite commutative rings, including ones with zero divisors
def ideals_of(R, add, mul):
    principal = {r: frozenset(mul(s, r) for s in R) for r in R}
    found = set(principal.values())
    while True:
        new = {frozenset(add(a, b) for a in I for b in J)
               for I, J in combinations(found, 2)} - found
        if not new:
            return found, principal
        found |= new

def test(name, R, add, mul):
    ids, pr = ideals_of(R, add, mul)
    princ = set(pr.values())
    n = 0; nonprincipal_I = 0
    for I in ids:
        for J in ids:
            if not I <= J: continue
            K = frozenset(r for r in R if all(mul(r, j) in I for j in J))
            assert K in ids                       # K is an ideal
            if J in princ and K in princ:
                for b in R:
                    if pr[b] != J: continue
                    for c in R:
                        if pr[c] == K:
                            assert pr[mul(b, c)] == I   # I=(bc) for every choice of generators
                n += 1
            if I not in princ: nonprincipal_I += 1
    print(f"{name}: {len(ids)} ideals, {len(ids)-len(princ)} non-principal; "
          f"{n} pairs with J,K principal, all give I=(bc); {nonprincipal_I} pairs with I non-principal")

for n in (12, 36):
    test(f"Z/{n}", list(range(n)), lambda a, b, n=n: (a+b) % n, lambda a, b, n=n: a*b % n)

# F_2[x,y]/(x,y)^2: elements (a,b,c)=a+bx+cy
R = list(product(range(2), repeat=3))
test("F2[x,y]/(x,y)^2", R, lambda u, v: tuple((p+q) % 2 for p, q in zip(u, v)),
     lambda u, v: (u[0]*v[0] % 2, (u[0]*v[1]+u[1]*v[0]) % 2, (u[0]*v[2]+u[2]*v[0]) % 2))

# F_2[x,y]/(x^2,y^2): basis 1,x,y,xy
R = list(product(range(2), repeat=4))
def m(u, v):
    w = [0]*4
    for i in range(4):
        for j in range(4):
            if i & j == 0: w[i | j] ^= u[i] & v[j]
    return tuple(w)
test("F2[x,y]/(x^2,y^2)", R, lambda u, v: tuple(p ^ q for p, q in zip(u, v)), m)

# (a) Z[sqrt(-5)]: norm a^2+5b^2
norms = {a*a+5*b*b for a in range(-4, 5) for b in range(-2, 3)}
assert 2 not in norms and 3 not in norms
units = [(a, b) for a in range(-4, 5) for b in range(-2, 3) if a*a+5*b*b == 1]
assert sorted(units) == [(-1, 0), (1, 0)]
assert (1*1+5*1*1) == 6
print("Z[sqrt-5]: norms 2,3 not attained; units", units, "; N(1+-sqrt-5)=6, 6=2*3=(1+s)(1-s)")
print("ALL CHECKS PASSED")
