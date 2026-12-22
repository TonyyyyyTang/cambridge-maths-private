"""Blind rework check, IB/2008/P2/q10E."""
import random
from itertools import permutations
import sympy as sp
lam, t = sp.symbols('lambda t')

def sgn(p):
    return (-1)**sum(p[i] > p[j] for i in range(len(p)) for j in range(i + 1, len(p)))

def det(M):
    n = M.rows
    return sp.expand(sum(sgn(p) * sp.prod([M[i, p[i]] for i in range(n)]) for p in permutations(range(n))))

def p(M):
    return det(M - lam * sp.eye(M.rows))

# multiplicativity from the permutation formula, fully symbolic for n = 2, 3
for n in (2, 3):
    A = sp.Matrix(n, n, sp.symbols(f'a:{n*n}')); B = sp.Matrix(n, n, sp.symbols(f'b:{n*n}'))
    assert sp.expand(det(A * B) - det(A) * det(B)) == 0
A = sp.Matrix(2, 2, sp.symbols('a:4')); B = sp.Matrix(2, 2, sp.symbols('b:4'))
assert sp.expand(p(A * B) - p(B * A)) == 0
random.seed(1)
R = lambda n: sp.Matrix(n, n, lambda i, j: random.randint(-3, 3))
for n in (1, 2, 3, 4):
    for _ in range(4):
        A, B, C = R(n), R(n), R(n)
        A[n - 1, :] = A[0, :] if n > 1 else sp.zeros(1)     # singular A
        assert det(A) == 0
        assert p(A * B) == p(B * A)
        assert p(A * B * C) == p(B * C * A)                 # (ii)
        assert sp.expand(p(B * (A + t * sp.eye(n))) - p((A + t * sp.eye(n)) * B)) == 0
        assert sp.Poly(p(A), lam).coeff_monomial(lam**(n - 1)) == (-1)**(n - 1) * A.trace()
# (i) counterexample for each n = 2, 3, 4
def E(n, i, j):
    M = sp.zeros(n); M[i, j] = 1; return M
for n in (2, 3, 4):
    A, B, C = E(n, 0, 0), E(n, 0, 1), E(n, 1, 0)
    assert A * B * C == E(n, 0, 0) and A * C * B == sp.zeros(n)
    assert sp.expand(p(A * B * C) - (-lam)**(n - 1) * (1 - lam)) == 0
    assert sp.expand(p(A * C * B) - (-lam)**n) == 0
    assert p(A * B * C) != p(A * C * B)
print("PASS IB/2008/P2/q10E")
