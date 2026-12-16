"""Audit check for IB/2023/P4/q2G (locally uniform convergence).
Pure proof question; illustrate with exact/symbolic computations:
 (1) f_n(x) = x/n on X = R: f = 0; sup over (x0-1, x0+1) of |f_n| = (|x0|+1)/n -> 0 (locally
     uniform), sup over compact [-K,K] = K/n -> 0, but sup over R is infinite (not uniform):
     the compactness hypothesis in part 2 cannot be dropped.
 (2) f_n(x) = x^n on X = [0,1): locally uniform to 0 (sup on [0,b] is b^n for b<1), uniform on
     each compact subset, but sup over [0,1) is 1 for every n.
 (3) Without local uniformity continuity can fail: x^n on [0,1] -> indicator of {1}.
"""
import sympy as sp
x, n, K, b, x0 = sp.symbols('x n K b x0', positive=True)
# (1)
sup_local = (sp.Abs(x0) + 1) / n
assert sp.limit(sup_local, n, sp.oo) == 0
assert sp.limit(K / n, n, sp.oo) == 0
assert sp.limit(x / n, x, sp.oo) == sp.oo  # sup over R infinite for each n
print("(1) x/n: local sup (|x0|+1)/n -> 0, compact sup K/n -> 0, global sup = oo  OK")
# (2)
for bv in [sp.Rational(1, 2), sp.Rational(9, 10), sp.Rational(999, 1000)]:
    assert sp.limit(bv**n, n, sp.oo) == 0
for nv in [1, 5, 50]:
    assert sp.limit(x**nv, x, 1, dir='-') == 1  # sup over [0,1) equals 1
print("(2) x^n on [0,1): sup on [0,b] = b^n -> 0; sup on [0,1) = 1  OK")
# (3)
assert sp.limit(sp.Rational(1)**n, n, sp.oo) == 1
assert sp.limit(sp.Rational(1, 2)**n, n, sp.oo) == 0
print("(3) x^n on [0,1]: limit 0 for x<1, 1 at x=1 (discontinuous; no nbhd of 1 has uniform conv.)  OK")
print("all checks passed")
