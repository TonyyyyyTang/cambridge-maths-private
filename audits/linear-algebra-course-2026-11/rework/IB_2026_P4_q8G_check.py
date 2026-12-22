import numpy as np
from sympy import Matrix, I, sqrt, eye, diag, simplify, zeros
H = Matrix([[2, I], [-I, 2]])
U = Matrix([[I, -I], [1, 1]])/sqrt(2)
assert H.H == H
assert (U.H*U - eye(2)).applyfunc(simplify) == zeros(2, 2)
assert (U.inv()*H*U - diag(3, 1)).applyfunc(simplify) == zeros(2, 2)
assert H.eigenvals() == {1: 1, 3: 1}
B = (U*diag(sqrt(3), 1)*U.H).applyfunc(simplify)   # part (b) construction applied to H
assert (B*B - H).applyfunc(simplify) == zeros(2, 2) and (B.H - B).applyfunc(simplify) == zeros(2, 2)
rng = np.random.default_rng(2)
for n in range(1, 7):
    for _ in range(20):
        M = rng.normal(size=(n, n)) + 1j*rng.normal(size=(n, n))
        A = M + M.conj().T
        assert np.max(abs(np.linalg.eigvals(A).imag)) < 1e-9
        C = M.conj().T @ M + 0.1*np.eye(n)
        w, V = np.linalg.eigh(C); R = V @ np.diag(np.sqrt(w)) @ V.conj().T
        assert np.allclose(R @ R, C) and np.allclose(R, R.conj().T) and np.linalg.eigvalsh(R)[0] > 0
        w, V = np.linalg.eigh(A)
        X = rng.normal(size=(n, 500)) + 1j*rng.normal(size=(n, 500))
        q = np.sum(X.conj()*(A @ X), axis=0).real/np.sum(abs(X)**2, axis=0)
        assert q.max() <= w[-1] + 1e-9
        e = V[:, -1]; assert abs(np.vdot(e, A @ e).real/np.vdot(e, e).real - w[-1]) < 1e-9
print("PASS: U unitary with U^-1 H U = diag(3,1); square root and Rayleigh supremum verified")
