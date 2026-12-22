"""Checks for (b), (c) and an instance of (e)."""
import numpy as np
import sympy as sp

x, y, n = sp.symbols('x y n', positive=True)

# (c) exact difference from the limit x/y, and the bound 1/(n+1)
fn = (1 + n * x) / (1 + n * y)
diff = fn - x / y
assert sp.simplify(diff - (y - x) / (y * (1 + n * y))) == 0
assert sp.limit(fn, n, sp.oo) == x / y
assert sp.simplify(diff.subs({x: 2, y: 1}) + 1 / (n + 1)) == 0   # bound attained at (2,1)
g = np.linspace(1, 2, 401)
X, Y = np.meshgrid(g, g)
for k in (1, 2, 5, 20, 100, 1000):
    s = np.max(np.abs((1 + k * X) / (1 + k * Y) - X / Y))
    assert abs(s - 1 / (k + 1)) < 1e-12

# (b) counterexample f_n = g_n = x + 1/n on R
d = sp.expand((x + 1 / n) ** 2 - x ** 2)
assert sp.simplify(d - (2 * x / n + 1 / n ** 2)) == 0
assert sp.simplify(d.subs(x, n) - (2 + 1 / n ** 2)) == 0   # error > 2 at x = n
assert sp.limit(d.subs(x, n), n, sp.oo) == 2

# (e) boundedness matters: g(t)=t^2 on bounded f is fine, on f(x)=x it fails (the (b) example)
t = np.linspace(-1, 1, 2001)
errs = [np.max(np.abs((t + 1 / k) ** 2 - t ** 2)) for k in (1, 10, 100, 1000)]
assert all(abs(e - (2 / k + 1 / k ** 2)) < 1e-12 for e, k in zip(errs, (1, 10, 100, 1000)))
print("PASS (c) sup error exactly 1/(n+1), attained at (2,1); (b) error 2+1/n^2 at x=n; (e) bounded instance uniform")
