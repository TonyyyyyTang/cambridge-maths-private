import sympy as sp, math, random
from fractions import Fraction as Q
n = sp.symbols('n', positive=True, integer=True)
# (i) gap tends to 0, values stay 1 apart
a, b = sp.sqrt(2*sp.pi*n), sp.sqrt(2*sp.pi*n + sp.pi/2)
assert sp.limit(b-a, n, sp.oo) == 0
assert sp.sin(sp.expand(a**2)) == 0 and sp.simplify(sp.sin(sp.expand(b**2))) == 1
# (ii) both conventions for N; value n at n^2+n; 1-Lipschitz in exact arithmetic
def f(x, s):
    r = math.isqrt(int(x))
    return min(abs(x-m*m) for m in range(max(s, r-1), r+3))
for s in (0, 1):
    for m in range(1, 300): assert f(Q(m*m+m), s) == m
    random.seed(2)
    for _ in range(5000):
        u, v = Q(random.randrange(10**5), 97), Q(random.randrange(10**5), 97)
        assert abs(f(u, s)-f(v, s)) <= abs(u-v)
# (iii) |f| <= 1/(x+1); derivative unbounded, yet limit 0
x = sp.symbols('x', nonnegative=True)
g = sp.sin(x**3)/(x+1)
assert sp.limit(g, x, sp.oo) == 0
d = sp.diff(g, x)
assert abs(sp.N(d.subs(x, sp.cbrt(2*sp.pi*10**6)))) > 100
for k in range(4000):
    X = k/100
    assert abs(math.sin(X**3)/(X+1)) <= 1/(X+1) <= 1
print("PASS IB/analysis-ii/sheet-2/qx07")
