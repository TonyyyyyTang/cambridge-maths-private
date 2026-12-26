"""Cayley transform: exact tests on random rational skew matrices and rotations."""
import random
from sympy import Matrix, Rational, eye, zeros
random.seed(1)
def skew(n):
    M = zeros(n)
    for i in range(n):
        for j in range(i):
            M[i, j] = Rational(random.randint(-6, 6), random.randint(1, 4)); M[j, i] = -M[i, j]
    return M
for n in range(1, 6):
    for _ in range(4):
        I = eye(n); A = skew(n)
        assert (A + I).det() != 0                                   # (ii)
        assert A*(A+I).inv() == (A+I).inv()*A                       # (i)
        U = (I-A)*(I+A).inv()
        assert U.T*U == I and U.det() == 1                          # (iii)
        # (iv): orthogonal matrices built independently, as products of Householder reflections
        V = I
        for _ in range(2):
            v = Matrix([random.randint(-3, 3) for _ in range(n)])
            if v.norm() == 0: v[0] = 1
            V = V*(I - 2*v*v.T/(v.T*v)[0])
        assert V.T*V == I and V.det() == 1
        if (V+I).det() != 0:
            B = (I-V)*(I+V).inv()
            assert B.T == -B and (I-B)*(I+B).inv() == V
# non-skew B for contrast: the transform is not orthogonal
B = Matrix([[1, 2], [0, 3]]); W = (eye(2)-B)*(eye(2)+B).inv()
assert W.T*W != eye(2)
print("OK: Cayley transform tests n=1..5")
