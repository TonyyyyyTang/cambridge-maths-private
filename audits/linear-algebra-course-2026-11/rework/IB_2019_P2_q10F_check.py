"""Blind rework check, IB/2019/P2/q10F."""
import random
import sympy as sp
t = sp.symbols('t')

def minpoly(M):
    n = M.rows
    cols = [sp.eye(n).reshape(n * n, 1)]
    P = sp.eye(n)
    while True:
        P = P * M
        ns = sp.Matrix.hstack(*cols, P.reshape(n * n, 1)).nullspace()
        if ns:
            v = ns[0] / ns[0][len(cols)]
            return sp.Poly(sum(v[i] * t**i for i in range(len(cols) + 1)), t)
        cols.append(P.reshape(n * n, 1))

def diagble(M):          # over C: minimal polynomial squarefree
    m = minpoly(M)
    return sp.gcd(m, m.diff(t)).degree() == 0

T = sp.Poly(t, t)
# (c)
A = sp.Matrix([[0, 1], [0, 0]]); B = sp.Matrix([[1, 0], [0, 0]])
assert A * B == sp.zeros(2) and B * A == A
assert minpoly(A * B) == T and minpoly(B * A) == T**2
# here AB diagonalisable, BA not, (BA)^2 is
assert diagble(A * B) and not diagble(B * A) and diagble((B * A)**2)
# (a), (b), (d)
random.seed(3)
kinds = {'equal': 0, 'BA=t.AB': 0, 'AB=t.BA': 0}
ndiag = strict = 0
for k in range(250):
    n = random.choice((2, 3, 4))
    f = lambda i, j: random.choice((0, 0, 0, 1, -1, 2))
    A, B = sp.Matrix(n, n, f), sp.Matrix(n, n, f)
    X, Y = A * B, B * A
    assert X.charpoly(t) == Y.charpoly(t)
    a, b = minpoly(X), minpoly(Y)
    if a == b: kinds['equal'] += 1
    elif b == T * a: kinds['BA=t.AB'] += 1
    elif a == T * b: kinds['AB=t.BA'] += 1
    else: raise AssertionError((A, B))
    if diagble(X):
        ndiag += 1
        strict += not diagble(Y)
        assert diagble(Y**2)
assert min(kinds.values()) > 0 and strict > 0
print("cases:", kinds, "| AB diagonalisable:", ndiag, "of which BA not:", strict)
print("PASS IB/2019/P2/q10F")
