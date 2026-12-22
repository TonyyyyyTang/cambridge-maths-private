import sympy as sp, numpy as np
t = sp.symbols('t')
for n in (1, 2, 3):
    A = sp.Matrix(n, n, sp.symbols(f'a0:{n*n}')); H = sp.Matrix(n, n, sp.symbols(f'h0:{n*n}')); I = sp.eye(n)
    F = lambda X: X.T*X
    Phi = lambda X: F(X) + X - X.T - I
    # DF|_A(H) = A^T H + H^T A with remainder exactly H^T H
    assert (F(A+H)-F(A)-(A.T*H+H.T*A)-H.T*H).expand() == sp.zeros(n)
    # DPhi|_I (H) = 2H, from the derivative of t -> Phi(I+tH)
    assert (Phi(I+t*H).diff(t).subs(t, 0)-2*H).expand() == sp.zeros(n)
    # full Jacobian determinant at I is 2^(n^2)
    J = sp.Matrix(list(Phi(A))).jacobian(list(A)).subs(dict(zip(list(A), list(I))))
    assert J == 2*sp.eye(n*n)
    # Phi + Phi^T = 2(A^T A - I): so Phi(A) in T iff A in O
    P = Phi(A)
    assert (P+P.T-2*(A.T*A-I)).expand() == sp.zeros(n)
    # Ker DF|_I = skew matrices, dimension n(n-1)/2
    JF = sp.Matrix(list(F(A))).jacobian(list(A)).subs(dict(zip(list(A), list(I))))
    K = JF.nullspace()
    assert len(K) == n*(n-1)//2
    assert all((sp.Matrix(n, n, list(k))+sp.Matrix(n, n, list(k)).T) == sp.zeros(n) for k in K)
# numerics: invert Phi near 0 by Newton; skew values give orthogonal matrices, non-skew ones do not
rng = np.random.default_rng(3)
for n in (1, 2, 3, 4):
    I = np.eye(n); Phi = lambda X: X.T@X + X - X.T - I
    def inv(B):
        X = I.copy()
        for _ in range(50):
            J = np.array([(X.T@E+E.T@X+E-E.T).ravel() for E in np.eye(n*n).reshape(-1, n, n)]).T
            X = X - np.linalg.solve(J, (Phi(X)-B).ravel()).reshape(n, n)
        return X
    for _ in range(50):
        B = rng.normal(size=(n, n))*0.05; S = (B-B.T)/2
        X = inv(S); assert np.allclose(Phi(X), S) and np.allclose(X.T@X, I) and np.linalg.norm(X-I) < 0.5
        Y = inv(B); assert np.allclose(Phi(Y), B)
        assert np.allclose(Y.T@Y-I, (B+B.T)/2)
        # translation by R in O preserves O; chart Phi(R^T A) on RU
        R = np.linalg.qr(rng.normal(size=(n, n)))[0]
        W = R@X; assert np.allclose(W.T@W, I) and np.allclose(Phi(R.T@W), S)
print("PASS DF_A(H)=A^T H+H^T A, Ker DF_I=skew (dim n(n-1)/2), DPhi_I=2 id, Phi^-1(T)=O, charts verified")
