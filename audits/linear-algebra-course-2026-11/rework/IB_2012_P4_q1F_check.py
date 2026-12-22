import sympy as sp
import numpy as np

x = sp.Symbol('x')
def T(n):
    M = sp.zeros(n)
    for i in range(n):            # column i is T(e_i); n = 1 gives e_1 - e_1 = 0
        M[i, i] += 1
        M[(i + 1) % n, i] -= 1
    return M
for n in range(1, 9):
    A = T(n)
    P = sp.eye(n) - A
    assert P ** n == sp.eye(n)
    target = sp.expand((-1) ** n * ((1 - x) ** n - 1))
    assert sp.expand(A.charpoly(x).as_expr() - target) == 0
    assert sp.degree(sp.gcd(target, sp.diff(target, x)), x) == 0   # distinct roots
    An = np.array(A.tolist(), dtype=complex)
    w = np.exp(2j * np.pi / n)
    V = np.array([[w ** (-j * k) for k in range(n)] for j in range(1, n + 1)])
    D = np.diag([1 - w ** k for k in range(n)])
    assert np.allclose(An @ V, V @ D)
    assert np.allclose(V.conj().T @ V, n * np.eye(n))   # eigenvectors orthogonal, hence a basis
print('PASS: eigenvalues 1 - exp(2 pi i k/n), k = 0..n-1, all simple, n = 1..8')
