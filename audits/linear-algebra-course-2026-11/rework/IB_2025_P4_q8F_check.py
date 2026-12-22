import random
from itertools import product
import numpy as np
from sympy import Matrix, symbols, expand, diag, eye
random.seed(8); rng = np.random.default_rng(8)

def inertia(M):
    w = np.linalg.eigvalsh(np.array(M, dtype=float))
    return int((w > 1e-8).sum()), int((w < -1e-8).sum())

# inertia is unchanged under congruence; includes degenerate forms
for p, q, z in product(range(3), repeat=3):
    n = p + q + z
    if n == 0: continue
    D = np.diag([1.]*p + [-1.]*q + [0.]*z)
    while True:
        P = rng.integers(-3, 4, (n, n)).astype(float)
        if abs(np.linalg.det(P)) > .5: break
    assert inertia(P.T @ D @ P) == (p, q)

# isotropic subspaces: bound n attained by the hyperbolic form; dim E^perp = 2n - k
for n in range(1, 5):
    J = Matrix(2*n, 2*n, lambda i, j: 1 if abs(i - j) == n else 0)
    assert J.det() != 0
    E = eye(2*n)[:, :n]
    assert E.T*J*E == 0*eye(n)
    assert len((E.T*J).nullspace()) == n

# (l^2, s^2) = (sum l_i s_i x_i)^2, rank and signature in all cases for n = 3
X = Matrix(symbols('x1:4')); L = Matrix(symbols('l1:4')); T = Matrix(symbols('s1:4'))
H = (L*L.T).multiply_elementwise(T*T.T)
assert expand((X.T*H*X)[0] - sum(L[i]*T[i]*X[i] for i in range(3))**2) == 0
for l in product((-1, 0, 2), repeat=3):
    A = Matrix(l)*Matrix(l).T
    assert inertia(A) == ((1, 0) if any(l) else (0, 0))
    for s in product((-1, 0, 2), repeat=3):
        B = Matrix(s)*Matrix(s).T
        C = A.multiply_elementwise(B)
        assert inertia(C) == ((1, 0) if any(a*b for a, b in zip(l, s)) else (0, 0))

# Schur product: random PSD (including singular) forms
for _ in range(500):
    n = random.randint(1, 5)
    F = rng.normal(size=(n, random.randint(1, n))); G = rng.normal(size=(n, random.randint(1, n)))
    a, b = F @ F.T, G @ G.T
    assert np.linalg.eigvalsh(a*b).min() > -1e-9
    S = sum(np.outer(F[:, i]*G[:, j], F[:, i]*G[:, j]) for i in range(F.shape[1]) for j in range(G.shape[1]))
    assert np.allclose(S, a*b)

# the symmetric-coefficient convention is needed: (x1+x2)^2 written as x1^2+2x1x2+x2^2
N = Matrix([[1, 2], [0, 1]]); K = N.multiply_elementwise(N); v = Matrix([1, -1])
assert (v.T*N*v)[0] == 0 and (v.T*K*v)[0] == -2
print("PASS IB/2025/P4/q8F: inertia invariance, isotropic bound attained, rank/signature cases, Schur product PSD, convention example")
