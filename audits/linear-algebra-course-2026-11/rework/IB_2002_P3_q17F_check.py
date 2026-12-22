import random
from itertools import permutations
from math import prod
import sympy as sp

def sgn(p):
    return (-1) ** sum(p[a] > p[b] for a in range(len(p)) for b in range(a + 1, len(p)))

def leib(M):
    n = M.rows
    return sp.expand(sum(sgn(p) * prod(M[i, p[i]] for i in range(n)) for p in permutations(range(n))))

# row operation, fully symbolic n = 2, 3
lam = sp.Symbol('lam')
for n in (2, 3):
    A = sp.Matrix(n, n, sp.symbols(f'a:{n*n}'))
    for i in range(n):
        for j in range(n):
            if i != j:
                Ap = A.copy()
                Ap[j, :] = A[j, :] + lam * A[i, :]
                assert sp.expand(leib(Ap) - leib(A)) == 0

# block identities: symbolic n = 1, 2; random integers n = 3 (6x6 Leibniz)
random.seed(17)
def mats(n):
    if n < 3:
        return [sp.Matrix(n, n, sp.symbols(f'{c}:{n*n}')) for c in 'xyz']
    return [sp.Matrix(n, n, lambda i, j: random.randint(-4, 4)) for _ in range(3)]
for n in (1, 2, 3):
    A, B, C = mats(n)
    O, I = sp.zeros(n), sp.eye(n)
    X = sp.Matrix(sp.BlockMatrix([[A, B], [O, C]]))
    assert sp.expand(leib(X) - leib(A) * leib(C)) == 0
    M = sp.Matrix(sp.BlockMatrix([[B, I], [O, A]]))
    N = M.copy()
    for i in range(n):            # the n^2 row operations
        for k in range(n):
            N[n + i, :] = N[n + i, :] - A[i, k] * N[k, :]
    N = N.applyfunc(sp.expand)
    assert N == sp.Matrix(sp.BlockMatrix([[B, I], [-A * B, O]])).applyfunc(sp.expand)
    S = N.copy()
    for k in range(n):            # n column swaps
        S.col_swap(k, n + k)
    assert S == sp.Matrix(sp.BlockMatrix([[I, B], [O, -A * B]])).applyfunc(sp.expand)
    assert sp.expand(leib(S) - (-1) ** n * leib(N)) == 0
    assert sp.expand(leib(N) - leib(A * B)) == 0
    assert sp.expand(leib(A * B) - leib(A) * leib(B)) == 0
print('PASS: row operation, block formula, reduction and det(AB)=det(A)det(B)')
