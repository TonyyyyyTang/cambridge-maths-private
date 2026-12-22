"""Blind audit check: IB/2003/P4/q1F."""
import sympy as sp
x, t = sp.symbols('x t', nonnegative=True)
n = sp.symbols('n', positive=True)
f = x*sp.exp(-x/n)/n**2
d = sp.simplify(sp.diff(f, x))
assert sp.solve(d, x) == [n]
assert d.subs({x: n/2}).is_positive and d.subs({x: 2*n}).is_negative
sup = sp.simplify(f.subs(x, n))
assert sp.simplify(sup - sp.exp(-1)/n) == 0
assert sp.limit(sup, n, sp.oo) == 0
assert f.subs(x, 0) == 0 and sp.limit(f.subs(n, 3), x, sp.oo) == 0
assert sp.simplify(sp.integrate(f, (x, 0, sp.oo)) - 1) == 0
F = -(1 + x/n)*sp.exp(-x/n)
assert sp.simplify(sp.diff(F, x) - f) == 0
# finite interval [0,R]: the integral does tend to 0, consistent with the theorem
R = sp.symbols('R', positive=True)
assert sp.limit(1 - (1 + R/n)*sp.exp(-R/n), n, sp.oo) == 0
print("PASS: sup f_n = f_n(n) = 1/(en) -> 0; integral over [0,oo) = 1 for all n; over [0,R] -> 0")
