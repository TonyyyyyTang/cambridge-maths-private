"""Exact checks for the Householder QR and least squares of IB 2017 P2 q19C."""
from sympy import Matrix, eye, symbols, zeros, expand

A = Matrix([[1, 3, 3], [1, 3, 1], [1, 1, 1], [1, 1, -1]])
b = Matrix([1, 1, 3, -1])
u = Matrix([-1, 1, 1, 1])
Qm = eye(4) - 2*u*u.T/(u.T*u)[0]
assert Qm == Matrix([[1, 1, 1, 1], [1, 1, -1, -1], [1, -1, 1, -1], [1, -1, -1, 1]])/2
R = Qm*A
assert R == Matrix([[2, 4, 2], [0, 2, 2], [0, 0, 2], [0, 0, 0]])
assert Qm.T*Qm == eye(4) and Qm*R == A
c = Qm.T*b
assert c == Matrix([2, 0, 2, -2])
xs = R[:3, :].LUsolve(c[:3, :])
assert xs == Matrix([2, -1, 1])
r = A*xs - b
assert r == Matrix([1, -1, -1, 1]) and A.T*r == zeros(3, 1) and r.dot(r) == 4
assert (A.T*A).LUsolve(A.T*b) == xs          # normal equations, independent of QR
d = Matrix(symbols('d1:4'))
v = A*(xs+d) - b
assert expand(v.dot(v) - 4 - (A*d).dot(A*d)) == 0 and A.rank() == 3
print("R =", R.tolist(), " Q^T b =", list(c), " residual =", list(r))
print("PASS IB_2017_P2_q19C: QR exact, x* = (2, -1, 1), minimum norm 2")
