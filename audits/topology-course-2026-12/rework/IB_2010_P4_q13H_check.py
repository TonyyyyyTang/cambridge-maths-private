"""Blind audit check for IB/2010/P4/q13H.

1. sqrt(2) irrational (injectivity of p|_Z needs n = sqrt2*m only for m = n = 0).
2. Exact check: for eps = 1/4, no translate U + k (k in Z^2, k != 0) of the open segment
   U = {(x, sqrt2 x) : |x| < 1/2} meets the open ball B(0, eps).  (So inside B(0,eps),
   p^{-1}(p(U)) is just U.)  Verified symbolically for all k with |k_i| <= 3; the rework
   shows |m| >= 1 or |n| >= 1 forces distance >= 1/4 for all k.
3. Illustration of the failure of continuity of the inverse: integers t with
   dist(sqrt2*t, Z) tiny, so p(t, sqrt2 t) is close to p(0,0) in X while (t, sqrt2 t) is far
   from (0,0) in Z.
"""
import sympy as sp

r2 = sp.sqrt(2)
assert r2.is_rational is False
print("sqrt(2) rational?", r2.is_rational)

x = sp.symbols('x', real=True)
eps = sp.Rational(1, 4)
minimal = []
for m in range(-3, 4):
    for n in range(-3, 4):
        if (m, n) == (0, 0):
            continue
        d2 = (x + m)**2 + (r2*x + n)**2       # squared distance from origin
        # minimise over the closed interval |x| <= 1/2 (closure of U); exact
        crit = sp.solve(sp.diff(d2, x), x)
        cands = [c for c in crit if abs(c) <= sp.Rational(1, 2)] + [sp.Rational(-1, 2), sp.Rational(1, 2)]
        dmin2 = min(sp.nsimplify(sp.simplify(d2.subs(x, c))) for c in cands)
        assert sp.simplify(dmin2 - eps**2) >= 0 or float(dmin2) >= float(eps**2), (m, n, dmin2)
        minimal.append((float(sp.sqrt(dmin2)), m, n))
minimal.sort()
print("smallest distances from 0 to translated closed segments (dist, m, n):", minimal[:4])
assert minimal[0][0] >= 0.25

best = []
for t in range(1, 200000):
    v = t*2**0.5
    d = abs(v - round(v))
    if not best or d < best[-1][1]:
        best.append((t, d))
print("integers t with record-small dist(sqrt2*t, Z):", [(t, f"{d:.2e}") for t, d in best[-6:]])
# exact confirmation for the last record with sympy
t, _ = best[-1]
n = sp.Integer(round(t*2**0.5))
print("exact |sqrt2*%d - %d| =" % (t, n), sp.N(sp.Abs(r2*t - n), 15))
