"""Blind audit check, sheet-1 qx08: two-point Gauss-Legendre rule on [0,1]."""
import sympy as sp
x, a1, a2, x1, x2, b, c = sp.symbols('x a1 a2 x1 x2 b c')
I = lambda g: sp.integrate(g, (x, 0, 1))
s = sp.solve([I(x**2+b*x+c), I(x*(x**2+b*x+c))], [b, c], dict=True)
assert s == [{b: -1, c: sp.Rational(1, 6)}]
n1, n2 = sp.Rational(1, 2)-sp.sqrt(3)/6, sp.Rational(1, 2)+sp.sqrt(3)/6
assert all(sp.expand(n**2-n+sp.Rational(1, 6)) == 0 for n in (n1, n2))
h = sp.Rational(1, 2)
for k in range(4):
    v = sp.expand(h*n1**k + h*n2**k)
    assert v == sp.Rational(1, k+1); print(f"x^{k}: rule {v} = integral {I(x**k)}")
v4 = sp.expand(h*n1**4 + h*n2**4)
assert v4 != sp.Rational(1, 5); print(f"x^4: rule {v4}, integral 1/5, not exact")
# independent route: solve the four moment equations directly
S = sp.solve([a1*x1**k + a2*x2**k - sp.Rational(1, k+1) for k in range(4)], [a1, a2, x1, x2], dict=True)
print("moment equations:", S)
assert len(S) == 2
for r in S:
    assert sp.simplify(r[a1]-h) == 0 and sp.simplify(r[a2]-h) == 0
    assert sp.simplify(r[x1]+r[x2]-1) == 0 and sp.simplify(r[x1]*r[x2]-sp.Rational(1, 6)) == 0
print("unique up to swapping the nodes: ok")
