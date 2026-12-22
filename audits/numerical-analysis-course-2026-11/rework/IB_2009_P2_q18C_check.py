"""Blind audit check: IB 2009 P2 q18C (Givens QR)."""
from sympy import Matrix, Rational, sqrt, eye, simplify, zeros, symbols, cos, sin
import numpy as np

r2 = sqrt(2)
A = Matrix([[1, 3, 2], [1, 4, 4], [r2, 7/r2, 4*r2]])


def givens(m, p, q, c, s):
    G = eye(m)
    G[p-1, p-1] = c; G[q-1, q-1] = c
    G[p-1, q-1] = s; G[q-1, p-1] = -s
    return G


# general form is orthogonal with determinant 1
t = symbols('t', real=True)
G = givens(4, 2, 4, cos(t), sin(t))
assert (G.T*G).applyfunc(simplify) == eye(4) and simplify(G.det()) == 1

O12 = givens(3, 1, 2, 1/r2, 1/r2)
B = (O12*A).applyfunc(simplify)
assert B == Matrix([[r2, 7/r2, 3*r2], [0, 1/r2, r2], [r2, 7/r2, 4*r2]])
O13 = givens(3, 1, 3, 1/r2, 1/r2)
R = (O13*B).applyfunc(simplify)
assert R == Matrix([[2, 7, 7], [0, 1/r2, r2], [0, 0, 1]])
Q = ((O13*O12).T).applyfunc(simplify)
h = Rational(1, 2)
assert (Q - Matrix([[h, -1/r2, -h], [h, 1/r2, -h], [1/r2, 0, 1/r2]])).applyfunc(simplify) == zeros(3)
assert (Q.T*Q).applyfunc(simplify) == eye(3)
assert (Q*R - A).applyfunc(simplify) == zeros(3)

# annihilating a chosen (q, j) entry of random matrices, degenerate case included
rng = np.random.default_rng(0)
for trial in range(300):
    m = int(rng.integers(2, 7))
    M = rng.normal(size=(m, m))
    p, q = sorted(rng.choice(m, 2, replace=False)); j = int(rng.integers(m))
    if trial % 10 == 0:
        M[p, j] = M[q, j] = 0
    r = np.hypot(M[p, j], M[q, j])
    c, s = (M[p, j]/r, M[q, j]/r) if r else (1.0, 0.0)
    W = np.eye(m); W[p, p] = W[q, q] = c; W[p, q] = s; W[q, p] = -s
    N = W @ M
    assert abs(N[q, j]) < 1e-12 and abs(N[p, j] - r) < 1e-12
    assert np.allclose(W.T @ W, np.eye(m))
print("PASS: IB 2009 P2 q18C Givens rotations, Q and R verified exactly")
