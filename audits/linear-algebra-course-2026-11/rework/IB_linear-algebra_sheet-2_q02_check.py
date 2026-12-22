"""Bases as columns of matrices. coords(X,Y) = Y^{-1}X has j-th column the Y-coordinates of x_j."""
import random
from sympy import Matrix
random.seed(2)
def gl(n):
    while True:
        M = Matrix(n, n, lambda i, j: random.randint(-3, 3))
        if M.det() != 0: return M
coords = lambda X, Y: Y.inv()*X
for n in (1, 2, 3, 4):
    for _ in range(5):
        B, P = gl(n), gl(n)
        S, T = B*P, B*P.inv()       # s_j = sum_i P_ij b_i ; t_j = sum_i (P^-1)_ij b_i
        assert S.det() != 0 and T.det() != 0
        # convention 1: [id]^X_Y = coordinates of X-vectors in Y;  C=S, D=T
        assert coords(S, B) == P and coords(B, T) == P
        # convention 2: [id]^X_Y = coordinates of Y-vectors in X;  C=T, D=S
        assert coords(B, T) == P and coords(S, B) == P
        # entrywise formula
        for j in range(n):
            assert S[:, j] == sum((P[i, j]*B[:, i] for i in range(n)), Matrix.zeros(n, 1))
            assert B[:, j] == sum((P[i, j]*T[:, i] for i in range(n)), Matrix.zeros(n, 1))
print("PASS IB/linear-algebra/sheet-2/q02: C=BP, D=BP^-1 give both change-of-basis matrices equal to P (swapped in the other convention)")
