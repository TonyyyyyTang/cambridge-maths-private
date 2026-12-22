"""Blind rework check, IB/2001/P1/q14C."""
import sympy as sp
from sympy.utilities.iterables import partitions
x = sp.symbols('x')

def J(l, k):
    return sp.Matrix(k, k, lambda i, j: l if i == j else (1 if j == i + 1 else 0))

def ev(p, M):
    R = sp.zeros(*M.shape)
    for c in sp.Poly(p, x).all_coeffs():
        R = R * M + c * sp.eye(M.rows)
    return R

def minpoly(M):
    """First linear dependence among I, M, M^2, ..."""
    n = M.rows
    cols = [sp.eye(n).reshape(n * n, 1)]
    P = sp.eye(n)
    while True:
        P = P * M
        ns = sp.Matrix.hstack(*cols, P.reshape(n * n, 1)).nullspace()
        if ns:
            v = ns[0] / ns[0][len(cols)]
            return sp.factor(sum(v[i] * x**i for i in range(len(cols) + 1)))
        cols.append(P.reshape(n * n, 1))

def same(p, q):
    return sp.expand(p - q) == 0

# (a)
M = sp.diag(J(2, 3), J(-1, 2))
t = (x - 2)**3 * (x + 1)**2
assert same(M.charpoly(x).as_expr(), t) and same(minpoly(M), t)
M1 = sp.diag(J(3, 2), J(3, 2), J(3, 1), J(1, 2))
M2 = sp.diag(J(3, 2), J(3, 1), J(3, 1), J(3, 1), J(1, 2))
for N in (M1, M2):
    assert same(N.charpoly(x).as_expr(), (x - 3)**5 * (x - 1)**2)
    assert same(minpoly(N), (x - 3)**2 * (x - 1)**2)
assert (M1 - 3 * sp.eye(7)).rank() == 4 and (M2 - 3 * sp.eye(7)).rank() == 3
# enumerate every Jordan type with this characteristic polynomial; count those with the minimal polynomial
types = []
for p in partitions(5):
    for q in partitions(2):
        blocks = [J(3, k) for k, m in p.items() for _ in range(m)] + [J(1, k) for k, m in q.items() for _ in range(m)]
        if same(minpoly(sp.diag(*blocks)), (x - 3)**2 * (x - 1)**2):
            types.append((dict(p), dict(q)))
assert len(types) == 2, types
print("Jordan types found:", types)

# (b) Lagrange projections on a conjugated example, and failure for a repeated / non-real root
S = sp.Matrix([[1, 2, 0, 1], [0, 1, 1, 0], [1, 0, 1, 1], [0, 0, 1, 1]])
assert S.det() != 0
A = S * sp.diag(2, 2, -1, 5) * S.inv()
lam = [2, -1, 5]
assert same(minpoly(A), sp.prod([x - l for l in lam]))
Ps = []
for l in lam:
    P = sp.eye(4)
    for k in lam:
        if k != l:
            P = P * (A - k * sp.eye(4)) / (l - k)
    assert (A - l * sp.eye(4)) * P == sp.zeros(4) and P * P == P
    Ps.append(P)
assert sum(Ps, sp.zeros(4)) == sp.eye(4)
assert sum(4 - (A - l * sp.eye(4)).rank() for l in lam) == 4
assert not J(2, 2).is_diagonalizable()
assert not sp.Matrix([[0, -1], [1, 0]]).is_diagonalizable(reals_only=True)
print("PASS IB/2001/P1/q14C")
