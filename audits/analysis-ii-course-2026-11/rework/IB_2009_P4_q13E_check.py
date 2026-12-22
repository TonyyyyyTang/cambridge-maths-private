"""Exact checks of the norm axioms on finite metric spaces and of the closure step."""
from fractions import Fraction as F
from itertools import combinations
import random
import sympy as sp

random.seed(13)


def lip(f, d):
    n = len(f)
    return max(abs(f[i] - f[j]) / d[i][j] for i, j in combinations(range(n), 2)) + max(map(abs, f))


def metric(n):
    # distances in [1,2] always satisfy the triangle inequality
    d = [[F(0)] * n for _ in range(n)]
    for i, j in combinations(range(n), 2):
        d[i][j] = d[j][i] = 1 + F(random.randint(0, 20), 20)
    return d


strict = 0
for _ in range(3000):
    n = random.randint(2, 6)
    d = metric(n)
    f = [F(random.randint(-9, 9), 3) for _ in range(n)]
    g = [F(random.randint(-9, 9), 3) for _ in range(n)]
    c = F(random.randint(-6, 6), 5)
    assert lip([c * a for a in f], d) == abs(c) * lip(f, d)
    s = lip([a + b for a, b in zip(f, g)], d)
    assert s <= lip(f, d) + lip(g, d)
    strict += s < lip(f, d) + lip(g, d)
    assert (lip(f, d) == 0) == all(a == 0 for a in f)
assert strict > 0
assert lip([F(0)] * 3, metric(3)) == 0

# Closure example on R: f_i(x) = sin(x/i)/2 + 1/(2i) has slope sup 1/(2i) and sup norm 1/2 + 1/(2i),
# so Lip(f_i) = 1/2 + 1/i <= 1 for i >= 2; pointwise limit 0, but Lip(f_i - 0) does not tend to 0.
x, i = sp.symbols('x i', positive=True)
fi = sp.sin(x / i) / 2 + 1 / (2 * i)
assert sp.limit(fi, i, sp.oo) == 0
slope = sp.diff(fi, x)
assert sp.simplify(slope - sp.cos(x / i) / (2 * i)) == 0
assert sp.limit(slope, x, 0) == 1 / (2 * i)
assert sp.simplify(fi.subs(x, sp.pi * i / 2) - (sp.Rational(1, 2) + 1 / (2 * i))) == 0
assert sp.limit(sp.Rational(1, 2) + 1 / i, i, sp.oo) == sp.Rational(1, 2)
print("PASS norm axioms on 3000 exact finite cases; closure example has pointwise limit 0 with Lip(f_i) -> 1/2")
