"""Blind-audit check for IB/2023/P2/q1E (exact integer arithmetic)."""
from sympy import symbols, solve, factorint
a = symbols('a', integer=True)
roots = sorted(int(r) for r in solve(a**2 - a, a))
idem = [(x, y) for x in roots for y in roots if (x - y) % 2 == 0]
print("integer idempotents:", roots, "; idempotents of R:", idem)
assert idem == [(0, 0), (1, 1)]
B = 7
R = [(x, y) for x in range(-B, B + 1) for y in range(-B, B + 1) if (x - y) % 2 == 0]
inR = lambda p: (p[0] - p[1]) % 2 == 0
assert (1, 1) in R
assert all(inR((p[0]-q[0], p[1]-q[1])) and inR((p[0]*q[0], p[1]*q[1])) for p in R for q in R)
print("closure under subtraction and multiplication: ok on box |a|,|b| <=", B)
assert inR((2, 0)) and inR((0, 2)) and (2*0, 0*2) == (0, 0)
print("zero divisors: (2,0)(0,2) = (0,0)")
# equivalence tested on Z/n: nontrivial idempotent <=> n not a prime power, and the splitting map is bijective
for n in range(2, 200):
    es = [e for e in range(2, n) if e*e % n == e]
    assert bool(es) == (len(factorint(n)) >= 2)
    for e in es[:2]:
        f = (1 - e) % n
        img = {(e*r % n, f*r % n) for r in range(n)}
        A, C = {e*r % n for r in range(n)}, {f*r % n for r in range(n)}
        assert len(img) == n == len(A)*len(C) and len(A) > 1 and len(C) > 1
print("Z/n, 2 <= n < 200: r -> (er,(1-e)r) is a bijection R -> eR x (1-e)R; idempotent criterion ok")
print("all assertions passed")
