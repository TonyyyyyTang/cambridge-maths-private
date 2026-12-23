"""Auditor's checks for IB/2008/P2/q11G (supplement the proof; exact arithmetic)."""
import random
from sympy import Matrix, Poly, symbols, zeros
X, Y = symbols("X Y")
random.seed(2008)
B = 4
Rmons = [(0, 0)] + [(i, j) for i in range(1, B) for j in range(1, B)]
def rnd(mons):
    return Poly({m: random.randint(-3, 3) for m in mons}, X, Y)
def inR(p):
    return all(c == 0 or m == (0, 0) or (m[0] > 0 and m[1] > 0) for m, c in p.terms())
# 1. subring closure on random elements
for _ in range(300):
    p, q = rnd(Rmons), rnd(Rmons)
    assert inR(p - q) and inR(p * q)
assert inR(Poly(1, X, Y)) and not inR(Poly(X, X, Y)) and not inR(Poly(Y, X, Y))
print("closure under - and *, contains 1, omits X and Y: ok (300 random pairs)")
# 2. key step: X-degree-1 part of r*f equals r(0,0) * (X-degree-1 part of f), f in I = XY F[X,Y]
Imons = [m for m in Rmons if m != (0, 0)]
row = lambda p: {m[1]: c for m, c in p.terms() if m[0] == 1 and c != 0}
for _ in range(300):
    r, f = rnd(Rmons), rnd(Imons)
    c = r.coeff_monomial(1)
    assert row(r * f) == {j: c * v for j, v in row(f).items() if c * v != 0}
print("X-degree-1 part of r f is r(0,0) times that of f: ok (300 random pairs)")
# 3. membership by linear algebra: X Y^m not in the R-ideal (XY,...,XY^(m-1)), but it is in the F[X,Y]-ideal
def member(target, gens, mult, D=6):
    cols = [Poly({m: 1}, X, Y) * g for g in gens for m in mult]
    idx = {}
    for p in cols + [target]:
        for m, _ in p.terms():
            idx.setdefault(m, len(idx))
    A = zeros(len(idx), len(cols) + 1)
    for k, p in enumerate(cols + [target]):
        for m, c in p.terms():
            A[idx[m], k] = c
    return A[:, :-1].rank() == A.rank()
allm = [(i, j) for i in range(3) for j in range(3)]
rm = [m for m in allm if m == (0, 0) or (m[0] and m[1])]
for m in range(2, 7):
    g = [Poly({(1, k): 1}, X, Y) for k in range(1, m)]
    t = Poly({(1, m): 1}, X, Y)
    assert not member(t, g, rm) and member(t, g, allm)
print("XY^m outside (XY,...,XY^(m-1))R but inside the F[X,Y]-ideal, m=2..6: ok")
