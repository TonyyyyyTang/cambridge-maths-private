"""Checks for the blind rework of IB/analysis-ii/sheet-2/qx82."""
import sympy as sp
s, t = sp.symbols('s t', real=True)
for n in (1, 2, 3):
    X = sp.Matrix(sp.symbols(f'x1:{n+1}', real=True)); Y = sp.Matrix(sp.symbols(f'y1:{n+1}', real=True))
    g = lambda u: u * X + (1 - u) * Y
    assert g(1) == X and g(0) == Y                               # f(1)=1, f(0)=0
    D = g(s) - g(t)
    assert sp.expand(D.dot(D) - (s - t)**2 * (X - Y).dot(X - Y)) == 0
# Hypotheses are needed: open unit disc E (not closed), x=(0,0) in E, y=(2,1) outside.
y = sp.Matrix([2, 1]); norm2 = sp.expand(((1 - t) * y).dot((1 - t) * y))
roots = [r for r in sp.solve(sp.Eq(norm2, 1), t) if 0 <= r <= 1]
assert len(roots) == 1
t0 = roots[0]
inE = lambda u: bool(norm2.subs(t, u) < 1)
h = sp.Rational(1, 10**6)
assert not inE(t0) and inE(t0 + h) and not inE(t0 - h)           # f jumps at t0, no value 1/2
# the crossing point is a limit of points of E outside E, so E is not closed
assert sp.simplify(norm2.subs(t, t0) - 1) == 0
print("PASS IB/analysis-ii/sheet-2/qx82: segment identity and endpoint values; jump occurs at boundary for non-clopen sample")
