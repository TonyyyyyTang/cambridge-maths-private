"""Check L on P_5, the Peano kernel, its sign and integral, N = 135 and sharpness."""
import sympy as sp
x, t = sp.symbols('x theta', real=True)
s = 1/sp.sqrt(3)
L = lambda f: sp.integrate(f, (x, -1, 1)) - f.subs(x, -s) - f.subs(x, s)
c = sp.symbols('c0:6')
assert sp.simplify(L(sum(c[j]*x**j for j in range(6))) - sp.Rational(8, 45)*c[4]) == 0

I = sp.integrate(sp.expand((x-t)**3), (x, t, 1))
assert sp.expand(I - (1-t)**4/4) == 0
right, left = (1-t)**4/4, (1+t)**4/4
mid = t**4/4 + (sp.Rational(3, 2)-sp.sqrt(3))*t**2 + sp.Rational(1, 4) - sp.sqrt(3)/9
assert sp.simplify(sp.expand(I - (s-t)**3 - mid)) == 0
assert sp.simplify(sp.expand(I - (s-t)**3 - (-s-t)**3 - left)) == 0
assert sp.simplify(mid.subs(t, s) - right.subs(t, s)) == 0
assert sp.simplify(mid.subs(t, -s) - left.subs(t, -s)) == 0

# sign: mid is a quadratic in u = theta^2 whose minimiser 2 sqrt3 - 3 exceeds s^2 = 1/3
assert (2*sp.sqrt(3) - 3 - sp.Rational(1, 3)).is_positive
assert sp.N(mid.subs(t, s)) > 0

pieces = ((left, -1, -s), (mid, -s, s), (right, s, 1))
integ = lambda g: sum(sp.integrate(sp.expand(k*g), (t, lo, hi)) for k, lo, hi in pieces)
total = sp.simplify(integ(sp.Integer(1)))
assert total == sp.Rational(2, 45) and total/6 == sp.Rational(1, 135)
for f in (x**4, x**6, x**7 + x**8):
    assert sp.simplify(L(f) - integ(sp.diff(f, x, 4).subs(x, t))/6) == 0
f = sp.exp(x)
assert abs(sp.N(L(f) - integ(sp.exp(t))/6, 30)) < 1e-12
# sharpness: |L(q)| = |24 c4|/135 for every quartic
assert sp.simplify(L(sum(c[j]*x**j for j in range(5))) - 24*c[4]/135) == 0
print("PASS IB/2026/P2/q17C: L(p)=8c4/45, n=3, int K=2/45, N=135, equality for quartics")
