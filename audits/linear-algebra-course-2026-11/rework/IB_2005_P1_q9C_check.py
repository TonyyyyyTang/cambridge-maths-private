import random
import sympy as sp

random.seed(5)
count = 0
for m in range(1, 5):
    for n in range(1, 6):
        for r in range(0, min(m, n) + 1):
            for _ in range(3):
                # random integer matrix, built to have rank at most r
                if r == 0:
                    A = sp.zeros(m, n)
                else:
                    B = sp.Matrix(m, r, lambda i, j: random.randint(-3, 3))
                    C = sp.Matrix(r, n, lambda i, j: random.randint(-3, 3))
                    A = B * C
                rk = A.rank()
                assert A.T.rank() == rk
                sols = A.nullspace()
                assert len(sols) == n - rk
                for x in sols:
                    assert A * x == sp.zeros(m, 1)
                if sols:
                    assert sp.Matrix.hstack(*sols).rank() == n - rk
                # annihilator of the row space W, built as in the proof:
                # extend a basis of W to a basis of R^n; the last n-k dual vectors span it
                W = [v.T for v in A.rowspace()]
                k = len(W)
                assert k == rk
                basis = list(W)
                for j in range(n):
                    e = sp.eye(n)[:, j]
                    if sp.Matrix.hstack(*basis, e).rank() > len(basis):
                        basis.append(e)
                P = sp.Matrix.hstack(*basis)
                D = P.inv()              # rows of D are the dual basis
                ann = D[k:, :]
                assert ann.rows == n - k and ann.rank() == n - k
                for w in W:
                    assert ann * w == sp.zeros(n - k, 1)
                # those functionals, read as vectors, solve Ax = 0
                assert A * ann.T == sp.zeros(m, n - k)
                count += 1
print(f"PASS: {count} random matrices: dual-basis annihilator and solution space both have dimension n-r")
