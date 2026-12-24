"""Blind audit check, sheet-3 qx03: exact tests of the span and rank claims."""
import random
from itertools import product
import sympy as sp

random.seed(3)
cnt = 0
for n in (1, 2, 3, 4, 5):
    for _ in range(40):
        L = sp.Matrix(n, n, lambda i, j: 1 if i == j else (random.randint(-2, 2) if i > j else 0))
        # small entries with many zeros, so that U is often singular
        U = sp.Matrix(n, n, lambda i, j: random.choice([0, 0, 1, -1, 2]) if i <= j else 0)
        A = L * U
        for k in range(1, n + 1):
            Lk, Uk = L[:k, :k], U[:k, :k]
            assert A[:k, :] == Lk * U[:k, :] and Lk.det() == 1
            r = A[:k, :].rank()
            assert r == U[:k, :].rank() == A[:k, :].col_join(U[:k, :]).rank()   # equal row spaces
            assert L[:, :k].rank() == k == L[:, :k].row_join(A[:, :k]).rank()    # columns of A inside span
            assert A[:, :k] == L[:, :k] * Uk
            assert A[:k, :k].rank() == Uk.rank() == A[:, :k].rank()              # rank H_k = rank B_k
            cnt += 1
print("random singular/nonsingular LU products: all", cnt, "(matrix, k) cases ok")

# Every 2x2 matrix over {-1,0,1}: LU exists iff rank H_1 = rank B_1 (LU decided directly).
bad = 0
for a, b, c, d in product((-1, 0, 1), repeat=4):
    exists = (a != 0) or (c == 0)     # u11=a, u12=b, need l21*a = c, then u22 = d-l21*b
    drop = sp.Matrix([[a]]).rank() < sp.Matrix([a, c]).rank()
    assert not (drop and exists)
    bad += drop
print("2x2 over {-1,0,1}:", bad, "of 81 have rank H_1 < rank B_1, none has an LU factorization")
