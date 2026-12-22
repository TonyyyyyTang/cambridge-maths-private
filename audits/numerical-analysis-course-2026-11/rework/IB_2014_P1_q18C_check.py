"""Exact checks for the Householder QR of IB 2014 P1 q18C."""
from sympy import Matrix, Rational as Q, eye, zeros, symbols, solve, linsolve, S

A = Matrix([[2, 5, 4], [2, 5, 1], [-2, 1, 5], [2, -1, 16]])
H = lambda u: eye(4) - 2*u*u.T/(u.T*u)[0]
u1, u2 = Matrix([1, -1, 1, -1]), Matrix([0, 0, 1, -2])
H1, H2 = H(u1), H(u2)
assert H1*A == Matrix([[4, 4, 8], [0, 6, -3], [0, 0, 9], [0, 0, 12]])
R = H2*H1*A
assert R == Matrix([[4, 4, 8], [0, 6, -3], [0, 0, 15], [0, 0, 0]])
Qm = H1*H2
assert Qm == Matrix([[5, 5, 1, -7], [5, 5, -1, 7], [-5, 5, 7, 1], [5, -5, 7, 1]])/10
assert Qm.T*Qm == eye(4) and Qm*R == A and A.rank() == 3

lam = symbols('lam')
b = Matrix([1+lam, 2, 3, 4])
c = Qm.T*b
assert (c[3] - Q(7, 10)*(2-lam)).expand() == 0
assert solve(c[3], lam) == [2]
xs = Matrix([-Q(5, 12), Q(1, 2), Q(1, 3)])
assert A*xs == b.subs(lam, 2)
# independent of QR: the augmented determinant vanishes only at lam = 2
d = A.row_join(b).det()
assert solve(d, lam) == [2]
for v in (0, 1, 3):
    assert linsolve((A, b.subs(lam, v))) == S.EmptySet
print("R =", R.tolist(), " Q^T b =", [e.expand() for e in c])
print("PASS IB_2014_P1_q18C: QR exact, lambda = 2, x = (-5/12, 1/2, 1/3)")
