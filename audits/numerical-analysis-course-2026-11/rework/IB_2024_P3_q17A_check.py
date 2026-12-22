"""Blind audit check: IB 2024 P3 q17A (Peano kernel)."""
from sympy import symbols, solve, Rational as F, diff, integrate, expand, factor, exp, Poly
import numpy as np

x, t = symbols('x t', real=True)
a = symbols('a0:4'); X = [-1, 0, 1, 2]
sol = solve([diff(x**k, x, 2).subs(x, -1)-sum(c*(F(p)**k if k else 1) for c, p in zip(a, X))
             for k in range(4)], a, dict=True)
assert len(sol) == 1
co = [sol[0][s] for s in a]
assert co == [2, -5, 4, -1]


def e(f):
    return diff(f, x, 2).subs(x, -1)-sum(c*f.subs(x, p) for c, p in zip(co, X))


assert e(x**4) == e((x+1)**4) == 22

# K(t) = e_x[(x-t)_+^3], t in [-1,2]
pieces = []
for lo in (-1, 0, 1):          # on (lo, lo+1) only nodes >= lo+1 contribute
    pieces.append((lo, expand(-sum(c*(p-t)**3 for c, p in zip(co, X) if p > lo))))
assert expand(pieces[0][1]-2*(t+1)*(2-2*t-t**2)) == 0
assert expand(pieces[1][1]-((2-t)**3-4*(1-t)**3)) == 0
assert expand(pieces[2][1]-(2-t)**3) == 0
for lo, K in pieces:
    v = np.array([float(K.subs(t, lo+F(i, 200))) for i in range(201)])
    assert v.min() >= 0
I = sum(integrate(K, (t, lo, lo+1)) for lo, K in pieces)
assert I == F(11, 2) and I/6 == F(11, 12) == e((x+1)**4)/24
# theorem itself, on test functions
for f in (x**4, x**5-2*x**6, exp(x)):
    rhs = sum(integrate(expand(K*diff(f, x, 4).subs(x, t)), (t, lo, lo+1)) for lo, K in pieces)/6
    assert abs(float(rhs-e(f))) < 1e-10
print("PASS: IB 2024 P3 q17A coefficients (2,-5,4,-1), K>=0 and c = 11/12 verified")
