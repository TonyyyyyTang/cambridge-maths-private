"""Exact checks for the Householder least-squares question (blind rework)."""
import sympy as sp

# (a) orthogonality with symbolic u
us = sp.Matrix(sp.symbols("u1:5", real=True))
Hs = sp.eye(4) - 2 * us * us.T / us.dot(us)
assert (Hs.T * Hs - sp.eye(4)).applyfunc(sp.simplify) == sp.zeros(4)
assert Hs == Hs.T
print("(a) H^T H = I symbolically for m = 4")

A = sp.Matrix([[1, 2], [0, 4], [0, 2], [0, 4]])
b = sp.Matrix([1, 1, 2, -1])
want = sp.Matrix([sp.Rational(7, 9), sp.Rational(1, 9)])
for u, d in ((sp.Matrix([0, -2, 2, 4]), 6), (sp.Matrix([0, 10, 2, 4]), -6)):
    H = sp.eye(4) - 2 * u * u.T / u.dot(u)
    assert H.T * H == sp.eye(4)
    HA, Hb = H * A, H * b
    assert HA == sp.Matrix([[1, 2], [0, d], [0, 0], [0, 0]])
    x = HA[:2, :].solve(Hb[:2, :])
    assert x == want
    assert Hb[2] ** 2 + Hb[3] ** 2 == sp.Rational(50, 9)
    print("u =", list(u), " HA =", HA.tolist(), " Hb =", list(Hb), " x =", list(x))

# independent: normal equations, and (b) for the quadratic form itself
assert (A.T * A).solve(A.T * b) == want
r = A * want - b
assert A.T * r == sp.zeros(2, 1) and r.dot(r) == sp.Rational(50, 9)
y = sp.Matrix(sp.symbols("y1 y2", real=True))
e0, e1 = A * y - b, H * A * y - H * b
assert sp.expand(e0.dot(e0) - e1.dot(e1)) == 0
assert A.rank() == 2
print("normal equations agree; residual norm^2 =", r.dot(r))
print("PASS IB/2008/P2/q18D")
