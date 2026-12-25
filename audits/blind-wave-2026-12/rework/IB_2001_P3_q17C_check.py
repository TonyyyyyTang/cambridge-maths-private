"""Random nilpotent matrices: build the kernel-chain basis and test the claims exactly."""
import random
import sympy as sp
random.seed(3)
t = sp.symbols('t')

def unimodular(n):
    L = sp.Matrix(n, n, lambda i, j: 1 if i == j else (random.randint(-2, 2) if i > j else 0))
    U = sp.Matrix(n, n, lambda i, j: 1 if i == j else (random.randint(-2, 2) if i < j else 0))
    return L * U

def nilpotent(n):
    # direct sum of Jordan blocks of random sizes, conjugated by a dense integer matrix
    J = sp.zeros(n)
    for i in range(n - 1):
        J[i, i + 1] = random.randint(0, 1)
    P = unimodular(n)
    return P * J * P.inv()

def kernel_chain_basis(A):
    n, basis, j = A.rows, [], 1
    while len(basis) < n:
        for v in (A**j).nullspace():
            if sp.Matrix.hstack(*basis, v).rank() == len(basis) + 1:
                basis.append(v)
        j += 1
    return sp.Matrix.hstack(*basis)

for n in (1, 2, 3, 4, 5, 6):
    for _ in range(4):
        A = nilpotent(n)
        Q = kernel_chain_basis(A)
        T = Q.inv() * A * Q
        assert all(T[i, j] == 0 for i in range(n) for j in range(n) if i >= j)
        assert A**n == sp.zeros(n)
        cp = (sp.eye(n) + A).charpoly(t).as_expr()
        assert sp.expand(cp - (t - 1)**n) == 0
print("kernel-chain basis strictly upper triangular, A^n=0, charpoly(I+A)=(t-1)^n: ok")
M = sp.Matrix(4, 4, lambda i, j: int(j == i + 1))
assert M**4 == sp.zeros(4) and M**3 != sp.zeros(4)
A, B = sp.Matrix([[0, 1], [0, 0]]), sp.Matrix([[0, 0], [1, 0]])
C = (sp.eye(2) + A) * (sp.eye(2) + B)
assert A**2 == B**2 == sp.zeros(2)
print("M^4=0, M^3!=0: ok;  (I+A)(I+B) =", C.tolist(), "eigenvalues", C.eigenvals())
assert 1 not in C.eigenvals()
