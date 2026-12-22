"""Two non-similar nilpotent 4x4 matrices with equal characteristic and minimal polynomials; 3x3 has none."""
import sympy as sp
from itertools import combinations_with_replacement as cwr
t = sp.symbols("t")
def J(blocks):
    return sp.diag(*[sp.Matrix(k, k, lambda i, j: l if i == j else int(j == i+1)) for l, k in blocks])
A, B = J([(0, 2), (0, 2)]), J([(0, 2), (0, 1), (0, 1)])
for M in (A, B):
    assert sp.expand(M.charpoly(t).as_expr() - t**4) == 0
    assert M != sp.zeros(4) and M**2 == sp.zeros(4)      # minimal polynomial t^2
assert (A.rank(), B.rank()) == (2, 1)
def parts(n, mx=None):
    mx = mx or n
    if n == 0: yield (); return
    for k in range(min(n, mx), 0, -1):
        for r in parts(n-k, k): yield (k,)+r
def data(p): return (sum(p), max(p))     # nilpotent part: (char exponent, min exponent)
# for one eigenvalue, sizes <= 3 are determined by (sum, max); size 4 has exactly one collision
for n in (1, 2, 3):
    ps = list(parts(n)); assert len({data(p) for p in ps}) == len(ps)
ps = list(parts(4))
assert [(p, q) for i, p in enumerate(ps) for q in ps[i+1:] if data(p) == data(q)] == [((2, 2), (2, 1, 1))]
print("PASS: chi = t^4, m = t^2 for both, ranks 2 and 1; no collision in size <= 3")
