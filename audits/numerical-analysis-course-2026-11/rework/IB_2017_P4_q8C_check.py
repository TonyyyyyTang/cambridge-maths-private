"""Blind audit check, IB/2017/P4/q8C."""
import sympy as sp

lam = sp.symbols('lambda', real=True)
A = sp.Matrix([[1,1,1,1],[1,5,5,5],[1,5,14,14],[1,5,14,lam]])
L = sp.Matrix(4, 4, lambda i, j: 1 if i >= j else 0)
D = sp.diag(1, 4, 9, lam-14)
assert (L*D*L.T - A).expand() == sp.zeros(4)
assert [A[:k,:k].det().expand() for k in (1, 2, 3)] == [1, 4, 36]
assert sp.expand(A.det() - 36*(lam-14)) == 0
for v in (-5, 0, 13, sp.Rational(1399, 100), 14, sp.Rational(1401, 100), 15, 30):
    assert bool(A.subs(lam, v).is_positive_definite) == (v > 14), v
v = sp.Matrix([0, 0, -1, 1])
assert sp.expand((v.T*A*v)[0] - (lam-14)) == 0
G = sp.Matrix([[1,0,0,0],[1,2,0,0],[1,2,3,0],[1,2,3,4]])
A30 = A.subs(lam, 30)
assert G*G.T == A30 and A30.cholesky() == G
print("PASS: A=LDL^T with D=diag(1,4,9,lambda-14); PD iff lambda>14; Cholesky factor at 30 confirmed")
