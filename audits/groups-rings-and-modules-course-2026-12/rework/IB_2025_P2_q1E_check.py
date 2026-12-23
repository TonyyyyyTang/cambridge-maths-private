"""Blind audit checks for IB/2025/P2/q1E (exact arithmetic, SymPy)."""
import random
import sympy as sp

x, y = sp.symbols("x y")
random.seed(20251)


def rc():
    return sp.Integer(random.randint(-4, 4)) + sp.I * random.randint(-4, 4)


def elt(c=None):
    c = rc() if c is None else c
    f = c + sum(rc() * x**i for i in range(1, 4))
    g = c + sum(rc() * y**i for i in range(1, 4))
    return sp.expand(f), sp.expand(g)


def in_R(a):
    return sp.expand(a[0].subs(x, 0) - a[1].subs(y, 0)) == 0


def mul(a, b):
    return sp.expand(a[0] * b[0]), sp.expand(a[1] * b[1])


def sub(a, b):
    return sp.expand(a[0] - b[0]), sp.expand(a[1] - b[1])


# subring closure
assert in_R((sp.Integer(1), sp.Integer(1)))
for _ in range(40):
    a, b = elt(), elt()
    assert in_R(a) and in_R(b) and in_R(sub(a, b)) and in_R(mul(a, b))
# the condition is a real restriction
assert not in_R((sp.Integer(1), sp.Integer(0)))
print("subring closure: ok (40 random pairs)")

# kernel: (0,g) in R iff y | g; and (0, y h(y)) = (h(x), h(y)) * (0, y)
for _ in range(40):
    h = sum(rc() * y**i for i in range(4))
    k = (sp.Integer(0), sp.expand(y * h))
    assert in_R(k)
    hh = (sp.expand(h.subs(y, x)), sp.expand(h))
    assert in_R(hh) and mul(hh, (sp.Integer(0), y)) == k
assert not in_R((sp.Integer(0), 1 + y))
print("kernel = {(0, y h(y))} = R.(0,y): ok")

# zero divisors
u, v = (x, sp.Integer(0)), (sp.Integer(0), y)
assert in_R(u) and in_R(v) and mul(u, v) == (0, 0)
print("(x,0)(0,y) = (0,0) with both factors non-zero elements of R: ok")

# M = ker(R -> C) has dim M/M^2 = 2, so M is not even a principal ideal.
# Truncate at degree N: basis (x^i,0),(0,y^i), 1<=i<=N of M; M^2 spanned by products.
N = 6
basis = [(x**i, sp.Integer(0)) for i in range(1, N + 1)] + [
    (sp.Integer(0), y**i) for i in range(1, N + 1)]


def vec(a):
    return [a[0].coeff(x, i) for i in range(1, N + 1)] + [
        a[1].coeff(y, i) for i in range(1, N + 1)]


M2 = sp.Matrix([vec(mul(a, b)) for a in basis for b in basis])
assert 2 * N - M2.rank() == 2
print("dim_C M/M^2 = 2 (truncated linear algebra): ok, M needs two generators")
print("ALL CHECKS PASSED")
