import random
import sympy as sp

random.seed(10)
for n in range(1, 6):
    N = sp.Matrix(n, n, lambda i, j: 1 if i == j + 1 else 0)
    while True:
        R = sp.Matrix(n, n, lambda i, j: random.randint(-2, 2))
        if R.det() != 0:
            break
    A = R * N * R.inv()                       # generic nilpotent of index n
    assert A ** n == sp.zeros(n) and A ** (n - 1) != sp.zeros(n)
    y = next(sp.eye(n)[:, i] for i in range(n) if (A ** (n - 1))[:, i] != sp.zeros(n, 1))
    S = sp.Matrix.hstack(*[A ** i * y for i in range(n)])
    assert S.det() != 0
    for k in range(1, n + 3):
        assert S.inv() * A ** k * S == sp.Matrix(n, n, lambda i, j: 1 if i == j + k else 0)
    # solve the full linear system BA = AB: solution space is lower triangular Toeplitz
    b = sp.symbols(f'b:{n*n}')
    B = sp.Matrix(n, n, b)
    sol = sp.solve(list(B * N - N * B), b, dict=True)
    B = B.subs(sol[0]) if sol else B
    assert len(B.free_symbols) == n
    c = [B[i, 0] for i in range(n)]
    assert B == sp.Matrix(n, n, lambda i, j: c[i - j] if i >= j else 0)
    P = sp.zeros(n)
    for i in range(n):
        P += c[i] * N ** i
    assert P == B
print('PASS: cyclic basis, matrices of alpha^k, commutant = lower triangular Toeplitz, n = 1..5')
