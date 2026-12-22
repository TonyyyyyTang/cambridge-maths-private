"""Exact checks of the Householder QR factorisation (blind rework)."""
import sympy as sp


def H(u):
    return sp.eye(len(u)) - 2 * u * u.T / u.dot(u)


us = sp.Matrix(sp.symbols("u1:5", real=True))
assert (H(us).T * H(us) - sp.eye(4)).applyfunc(sp.simplify) == sp.zeros(4)
a, b = sp.Matrix([1, 2, 2, 4]), sp.Matrix([3, 0, 0, 4])   # both of length 5
assert a.dot(a) == b.dot(b) == 25 and H(a - b) * a == b
t, p = sp.symbols("t p", real=True)
a2, b2 = sp.Matrix([sp.cos(t), sp.sin(t)]), sp.Matrix([sp.cos(p), sp.sin(p)])
assert (H(a2 - b2) * a2 - b2).applyfunc(sp.simplify) == sp.zeros(2, 1)
print("H_u orthogonal; H_{a-b} a = b")

A = sp.Matrix([[1, -1, 4], [1, 4, -2], [1, 4, 2], [1, -1, 0]])
u1, u2 = sp.Matrix([-1, 1, 1, 1]), sp.Matrix([0, 1, 0, 1])
A1 = H(u1) * A
assert A1 == sp.Matrix([[2, 3, 2], [0, 0, 0], [0, 0, 4], [0, -5, 2]])
R = H(u2) * A1
assert R == sp.Matrix([[2, 3, 2], [0, 5, -2], [0, 0, 4], [0, 0, 0]])
Q = H(u1) * H(u2)
assert Q == sp.Matrix([[1, -1, 1, -1], [1, 1, -1, -1], [1, 1, 1, 1], [1, -1, -1, 1]]) / 2
assert Q.T * Q == sp.eye(4) and Q * R == A
print("A1 =", A1.tolist())
print("Q =", Q.tolist())
print("R =", R.tolist())
print("PASS IB/2018/P1/q18D")
