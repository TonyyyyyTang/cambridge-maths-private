"""Audit check for IB/2020/P2/q2E.
1. Z(fg) = Z(f) u Z(g) for random integer polynomials (C is an integral domain).
2. For finite S, Z(prod_{s in S}(z - s)) = S.
3. Counterexample g(z,w) = z - w: (0,1) is outside Z(g); for random finite S, T with
   0 not in S, 1 not in T, an a outside S u T gives (a,a) in (C\\S)x(C\\T) n Z(g).
"""
import random
import sympy as sp

random.seed(20261216)
z, w = sp.symbols('z w')

def roots_set(p):
    p = sp.Poly(p, z)
    return set(sp.roots(p, multiple=False).keys()) if p.degree() > 0 else set()

for _ in range(20):
    f = sp.prod([z - random.randint(-5, 5) for _ in range(random.randint(1, 3))])
    g = sp.prod([z - random.randint(-5, 5) for _ in range(random.randint(1, 3))]) * random.randint(1, 4)
    assert roots_set(sp.expand(f * g)) == roots_set(f) | roots_set(g)

for _ in range(20):
    S = set(random.sample(range(-10, 10), random.randint(1, 6)))
    p = sp.prod([z - s for s in S])
    assert roots_set(sp.expand(p)) == {sp.Integer(s) for s in S}

G = z - w
assert G.subs({z: 0, w: 1}) != 0
for _ in range(200):
    S = set(random.sample(range(-20, 20), random.randint(0, 8))) - {0}
    T = set(random.sample(range(-20, 20), random.randint(0, 8))) - {1}
    a = next(n for n in range(-100, 100) if n not in S | T)
    assert a not in S and a not in T and G.subs({z: a, w: a}) == 0
print("Z(fg)=Z(f)uZ(g), Z(prod(z-s))=S, diagonal-meets-every-basic-nbhd: OK")
