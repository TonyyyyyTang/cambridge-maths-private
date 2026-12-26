"""f g = t g f : generic solution g is nilpotent; under (ii) f ~ diag(1,t,...,t^(n-1))."""
import random
import sympy as sp
random.seed(1)
def rnd(n):
    while True:
        P = sp.Matrix(n, n, lambda i, j: random.randint(-3, 3))
        if P.det() != 0: return P
def commutant(f, t):
    n = f.rows
    g = sp.Matrix(n, n, sp.symbols(f'g:{n*n}'))
    s = sp.solve(list(f*g - t*g*f), list(g), dict=True)
    return g.subs(s[0]) if s else g
def fill(g):
    return g.subs({x: random.randint(1, 5) for x in g.free_symbols})
# (i) full solution space of the linear equation, several spectra (repeats, negatives)
for t, ev in [(2, [1, 2, 4, 3]), (2, [1, 1, 2, 2]), (3, [-1, -3, 1, 3]), (sp.Rational(3, 2), [1, sp.Rational(3, 2), 5, 5])]:
    n = len(ev); P = rnd(n); f = P*sp.diag(*ev)*P.inv()
    g = fill(commutant(f, t))
    assert g != sp.zeros(n) and f*g == t*g*f and g**n == sp.zeros(n)
# (ii) v fixed by f, g^(n-1)v != 0 : spectrum forced
for n, t in [(1, 2), (2, 3), (3, 2), (4, sp.Rational(3, 2))]:
    P = rnd(n); f = P*sp.diag(*[t**k for k in range(n)])*P.inv()
    g = fill(commutant(f, t)); v = (f - sp.eye(n)).nullspace()[0]
    assert g**(n-1)*v != sp.zeros(n, 1)
# search: for n=3, t=2, spectra from a pool containing 1; hypothesis holds only for {1,2,4}
from itertools import combinations_with_replacement as cwr
pool = [sp.Rational(1, 4), sp.Rational(1, 2), 1, 2, 3, 4, 8, -1, -2]; good = []
for ev in cwr(pool, 3):
    if 1 not in ev: continue
    f = sp.diag(*ev); g = fill(commutant(f, 2))
    if any(g**2*v != sp.zeros(3, 1) for v in (f - sp.eye(3)).nullspace()): good.append(ev)
assert good == [(1, 2, 4)], good
print("PASS: generic g nilpotent; only spectrum in the search pool allowing (ii) for n=3,t=2 is", good)
