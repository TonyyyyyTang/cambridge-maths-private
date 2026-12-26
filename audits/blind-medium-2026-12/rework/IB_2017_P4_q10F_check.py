"""Rows = functionals on R^n, columns = vectors."""
import random
from sympy import Matrix, eye, zeros
random.seed(5)
for n in range(1, 6):
    for _ in range(10):
        T = Matrix(n, n, lambda i, j: random.randint(-4, 4))
        if T.det() == 0: continue
        X = T.inv()                       # columns: basis of X whose dual basis is the rows of T
        assert T*X == eye(n)
        for r in range(n):                # proper W = span(first r functionals): x_n is killed
            x = X[:, n-1]; assert x != zeros(n, 1) and T[:r, :]*x == zeros(r, 1)
# polynomials: finitely supported sequences separate, (1,1,1,...) is not one of them
for _ in range(200):
    p = [random.randint(-2, 2) for _ in range(random.randint(1, 8))]
    if any(p):
        i = next(i for i, c in enumerate(p) if c)
        s = [int(j == i) for j in range(len(p))]
        assert sum(a*b for a, b in zip(s, p)) == p[i] != 0
print("OK: dual-basis and separation tests")
