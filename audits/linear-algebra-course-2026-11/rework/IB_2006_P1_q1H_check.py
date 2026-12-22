"""Check J_2(1) + (-I_{n-2}) has minimal polynomial (t-1)^2(t+1), computed from scratch."""
import sympy as sp
t = sp.symbols('t')


def minpoly(A):
    """Monic polynomial from the first linear dependence among I, A, A^2, ..."""
    n = A.rows
    cols = [sp.eye(n).reshape(n * n, 1)]
    P = sp.eye(n)
    while True:
        P = P * A
        cols.append(P.reshape(n * n, 1))
        ker = sp.Matrix.hstack(*cols).nullspace()
        if ker:
            assert len(ker) == 1          # uniqueness of the monic relation
            v = ker[0] / ker[0][-1]
            return sp.expand(sum(v[i] * t**i for i in range(len(v))))


target = sp.expand((t - 1)**2 * (t + 1))
for n in range(3, 9):
    A = sp.diag(sp.Matrix([[1, 1], [0, 1]]), -sp.eye(n - 2))
    I = sp.eye(n)
    assert A.shape == (n, n)
    assert (A - I)**2 * (A + I) == sp.zeros(n)
    assert (A - I) * (A + I) != sp.zeros(n)
    assert (A - I)**2 != sp.zeros(n)
    assert minpoly(A) == target
# real matrix with non-real eigenvalues still has a real minimal polynomial
R = sp.Matrix([[0, -1, 0], [1, 0, 0], [0, 0, 2]])
assert minpoly(R) == sp.expand((t**2 + 1) * (t - 2))
# genuinely complex matrix: coefficients need not be real
assert minpoly(sp.diag(sp.I, sp.I)) == t - sp.I
print("PASS IB/2006/P1/q1H: minimal polynomial (t-1)^2(t+1) for n=3..8")
