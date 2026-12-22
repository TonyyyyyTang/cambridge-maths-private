"""Blind audit checks for IB/2006/P2/q3F."""
import sympy as sp

x = sp.symbols('x', positive=True)
n = sp.symbols('n', positive=True, integer=True)

# (i) pointwise limit 0, but f_n(1/n) = 1 and sup over (0,1) is infinite
f = 1/(n*x)
assert sp.limit(f, n, sp.oo) == 0
assert sp.simplify(f.subs(x, 1/n)) == 1
assert sp.limit(f, x, 0, '+') == sp.oo
assert all(0 < sp.Rational(1, k) < 1 for k in range(2, 50))

# (ii) pointwise limit 1; sup over (0,1) of 1-e^{-x/n} is 1-e^{-1/n} <= 1/n -> 0
g = sp.exp(-x/n)
assert sp.limit(g, n, sp.oo) == 1
assert sp.simplify(sp.diff(1 - g, x) - sp.exp(-x/n)/n) == 0   # increasing in x
s = 1 - sp.exp(-1/n)
assert sp.limit(s, n, sp.oo) == 0
for k in (1, 2, 3, 10, 100, 1000):
    assert 0 < sp.N(s.subs(n, k), 30) < sp.Rational(1, k)

# integral theorem illustrated by (ii) on [0,1]: |int f_n - 1| <= 1/n
I = sp.integrate(sp.exp(-x/n), (x, 0, 1))
assert sp.simplify(I - n*(1 - sp.exp(-1/n))) == 0
assert sp.limit(I, n, sp.oo) == 1
for k in (1, 5, 50, 500):
    assert abs(sp.N(I.subs(n, k) - 1, 30)) <= sp.Rational(1, k)
print("PASS IB/2006/P2/q3F: (i) not uniform (f_n(1/n)=1), (ii) uniform (sup = 1-e^{-1/n} <= 1/n)")
