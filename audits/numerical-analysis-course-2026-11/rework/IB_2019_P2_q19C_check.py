"""Exact checks for the Gram-Schmidt QR and least squares of IB 2019 P2 q19C."""
from sympy import Matrix, Rational as Q, eye, symbols, zeros, expand, sqrt

A = Matrix([[1, 1, 1], [1, 0, 1], [1, 1, 0], [1, 0, 0]])
b = Matrix([1, 2, 3, 6])
# Gram-Schmidt performed from scratch
q, R = [], zeros(4, 3)
for j in range(3):
    d = A[:, j]
    for i, qi in enumerate(q):
        R[i, j] = qi.dot(A[:, j])
        d = d - R[i, j]*qi
    R[j, j] = sqrt(d.dot(d))
    q.append(d/R[j, j])
assert R == Matrix([[2, 1, 1], [0, 1, 0], [0, 0, 1], [0, 0, 0]])
q.append(Matrix([1, -1, -1, 1])/2)
Qm = Matrix.hstack(*q)
assert Qm == Matrix([[1, 1, 1, 1], [1, -1, 1, -1], [1, 1, -1, -1], [1, -1, -1, 1]])/2
assert Qm.T*Qm == eye(4) and Qm*R == A
c = Qm.T*b
assert c == Matrix([6, -2, -3, 1])
xs = R[:3, :].LUsolve(c[:3, :])
assert xs == Matrix([Q(11, 2), -2, -3])
r = A*xs - b
assert A.T*r == zeros(3, 1) and r.dot(r) == 1 and r == Matrix([-1, 1, 1, -1])/2
assert (A.T*A).LUsolve(A.T*b) == xs          # normal equations, independent of QR
d = Matrix(symbols('d1:4'))
v = A*(xs+d) - b
assert expand(v.dot(v) - 1 - (A*d).dot(A*d)) == 0 and A.rank() == 3
print("R =", R.tolist(), " Q^T b =", list(c), " residual =", list(r))
print("PASS IB_2019_P2_q19C: QR exact, x* = (11/2, -2, -3), minimum norm 1")
