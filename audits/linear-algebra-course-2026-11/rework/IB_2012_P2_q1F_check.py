"""det of a block upper triangular matrix, by the Leibniz formula, fully symbolic for small n,m."""
import sympy as sp
from sympy.combinatorics import Permutation
from itertools import permutations
def leib(M):
    N = M.shape[0]; t = 0
    for p in permutations(range(N)):
        term = sp.Integer(Permutation(list(p)).signature())
        for j in range(N):
            term *= M[p[j], j]
            if term == 0: break
        t += term
    return sp.expand(t)
for n in range(1, 4):
    for m in range(1, 4):
        if n+m > 5: continue
        A = sp.Matrix(n, n, lambda i, j: sp.Symbol(f"a{i}{j}"))
        B = sp.Matrix(n, m, lambda i, j: sp.Symbol(f"b{i}{j}"))
        C = sp.Matrix(m, m, lambda i, j: sp.Symbol(f"c{i}{j}"))
        X = sp.Matrix(sp.BlockMatrix([[A, B], [sp.zeros(m, n), C]]))
        assert sp.expand(leib(X) - leib(A)*leib(C)) == 0
        if n + m <= 4:
            assert sp.expand(leib(X) - X.det()) == 0
        # sign multiplicativity and count of block-preserving permutations
        good = [p for p in permutations(range(n+m)) if set(p[:n]) == set(range(n))]
        assert len(good) == sp.factorial(n)*sp.factorial(m)
        for p in good:
            r = [k-n for k in p[n:]]
            assert Permutation(list(p)).signature() == Permutation(list(p[:n])).signature()*Permutation(r).signature()
print("PASS: det X = det A det C symbolically for all n,m in 1..3 with n+m<=5; signs multiply")
