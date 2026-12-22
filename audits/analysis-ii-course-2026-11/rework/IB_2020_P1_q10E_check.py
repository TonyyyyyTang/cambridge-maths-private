import numpy as np
import sympy as sp

A, H = sp.symbols('A H', commutative=False)
p = lambda X: X**3 - 3*X - 1
L = A**2*H + A*H*A + H*A**2 - 3*H
R = A*H**2 + H*A*H + H**2*A + H**3
assert sp.expand(p(A+H) - p(A) - L - R) == 0

t = sp.symbols('t')
assert sp.factor(p(t) - 1) == (t-2)*(t+1)**2
assert p(2) == 1 and p(-1) == 1

for n in (1, 2, 3, 4):
    I = np.eye(n)
    D = lambda M: np.kron(M@M, I) + np.kron(M, M.T) + np.kron(I, (M@M).T) - 3*np.eye(n*n)  # row-major vec
    P = lambda M: M@M@M - 3*M - I
    assert np.allclose(P(2*I), I) and np.allclose(P(-I), I)
    assert np.allclose(D(2*I), 9*np.eye(n*n)) and np.allclose(D(-I), 0)
    rng = np.random.default_rng(n)
    M, K = rng.normal(size=(2, n, n))
    lin = M@M@K + M@K@M + K@M@M - 3*K
    assert np.allclose(D(M)@K.ravel(), lin.ravel())
    e = 1e-5
    assert np.allclose((P(M+e*K)-P(M-e*K))/(2*e), lin, atol=1e-6)

    # explicit local inverse: f(X) = (p(2I+X)-I)/9 = X + (6X^2+X^3)/9; |f'-I| <= (12r+3r^2)/9 < 1/2 at r=1/3
    assert (12/3 + 3/9)/9 < .5
    op = lambda Z: np.linalg.norm(Z, 2)
    def q(B):
        Y = (B-I)/9
        X = np.zeros((n, n))
        for _ in range(200):
            X = Y - (6*X@X + X@X@X)/9
        assert op(X) < 1/3
        return 2*I + X
    prev = None
    for _ in range(50):
        E = rng.normal(size=(n, n)); E *= 1.499*rng.random()/op(E)
        B = I + E
        Q = q(B)
        assert np.allclose(P(Q), B, atol=1e-10)
        assert abs(np.linalg.det(D(Q))) > 1e-6
        if prev is not None:   # Lipschitz bound 2 for h, i.e. 2/9 for q
            assert op(Q-prev[1]) <= 2/9*op(B-prev[0]) + 1e-12
        prev = (B, Q)
print("PASS: derivative formula, p(2I)=p(-I)=I, p'(2I)=9 id, p'(-I)=0, local inverse near I")
