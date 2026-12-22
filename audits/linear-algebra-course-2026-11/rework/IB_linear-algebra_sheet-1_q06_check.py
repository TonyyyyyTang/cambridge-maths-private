"""Blind rework check, IB linear algebra sheet 1 q6.  Matrices over GF(2) as tuples of row bitmasks."""
from itertools import product
import sympy as sp

def mul(A, B):
    out = []
    for r in A:
        v = 0
        for i, b in enumerate(B):
            if r >> i & 1: v ^= b
        out.append(v)
    return tuple(out)

def rk(A):
    basis = []
    for r in A:
        for b in basis: r = min(r, r ^ b)
        if r: basis.append(r)
    return len(basis)

def ranks(A, n, K):
    P = tuple(1 << i for i in range(n)); out = [n]
    for _ in range(K):
        P = mul(P, A); out.append(rk(P))
    return out

# (i) every 3x3 and every 4x4 matrix over GF(2)
for n in (3, 4):
    for A in product(range(1 << n), repeat=n):
        r = ranks(A, n, n + 2)
        d = [r[k] - r[k + 1] for k in range(len(r) - 1)]
        assert min(d) >= 0 and all(d[k] >= d[k + 1] for k in range(len(d) - 1))
        for k in range(len(d)):
            if d[k] == 0: assert all(s == r[k] for s in r[k:])
# (ii) every strictly upper triangular 5x5 matrix over GF(2) (each nilpotent map has such a matrix)
found = set()
pos = [(i, j) for i in range(5) for j in range(i + 1, 5)]
for bits in product((0, 1), repeat=len(pos)):
    A = [0] * 5
    for (i, j), b in zip(pos, bits): A[i] |= b << j
    r = ranks(tuple(A), 5, 3)
    if r[3] == 0 and r[2] > 0: found.add((r[1], r[2]))
assert found == {(2, 1), (3, 1)}, found
# inequalities alone give the same list
ineq = {(a, b) for a in range(6) for b in range(1, 6) if 5 - a >= a - b >= b}
assert ineq == found
# explicit characteristic-0 examples
def N(*ks):
    return sp.diag(*[sp.Matrix(k, k, lambda i, j: int(j == i + 1)) for k in ks])
for M, want in ((N(3, 1, 1), (2, 1)), (N(3, 2), (3, 1))):
    assert ((M).rank(), (M**2).rank()) == want and M**3 == sp.zeros(5)
print("(rk a, rk a^2) in", sorted(found))
print("PASS IB/linear-algebra/sheet-1/q06")
