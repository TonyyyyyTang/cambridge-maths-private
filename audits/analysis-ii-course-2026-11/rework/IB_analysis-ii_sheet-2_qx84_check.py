import sympy as sp
x = sp.symbols('x', real=True)
# (iii) x^2 maps (-1,1) onto [0,1), which contains 0 but no negative point
im = sp.imageset(sp.Lambda(x, x**2), sp.Interval.open(-1, 1))
assert im == sp.Interval.Ropen(0, 1)
assert im.is_open is False and sp.Interval.open(-1, 1).is_open is True
# (v) step function: values only 0,1; values along -1/k and 1/k stay 1 apart
# (evaluated directly: SymPy 1.13.3 limit() of a Piecewise just evaluates at the point)
s = sp.Piecewise((0, x < 0), (1, True))
assert {s.subs(x, sp.Rational(k, 7)) for k in range(-50, 51)} == {0, 1}
assert s.subs(x, 0) == 1
for k in range(1, 200):
    assert s.subs(x, -sp.Rational(1, k)) == 0 and s.subs(x, sp.Rational(1, k)) == 1
# consistency with (i): the closed set {0} has non-closed preimage (-oo,0)
pre = sp.Interval.open(-sp.oo, 0)
assert pre.is_closed is False and all(s.subs(x, -sp.Rational(1, k)) == 0 for k in range(1, 50))
print("PASS IB/analysis-ii/sheet-2/qx84")
