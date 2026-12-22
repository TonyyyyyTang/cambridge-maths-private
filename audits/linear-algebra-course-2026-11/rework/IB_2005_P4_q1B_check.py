import numpy as np
rng = np.random.default_rng(1)
def cm(n): return rng.normal(size=(n, n)) + 1j*rng.normal(size=(n, n))
for n in range(1, 8):
    for _ in range(20):
        M = cm(n); A = M + M.conj().T
        w, X = np.linalg.eig(A)              # general solver: does not assume Hermitian
        assert np.max(abs(w.imag)) < 1e-9
        for i in range(n):
            for j in range(i):
                if abs(w[i]-w[j]) > 1e-2:
                    assert abs(np.vdot(X[:, i], X[:, j])) < 1e-9
        Q, _ = np.linalg.qr(cm(n))
        assert np.allclose(Q.conj().T @ Q, np.eye(n))
        assert np.allclose(abs(np.linalg.eigvals(Q)), 1)
# the Hermitian hypothesis matters: distinct eigenvalues, non-orthogonal eigenvectors
N = np.array([[1, 1], [0, 2]]); _, X = np.linalg.eig(N)
assert abs(np.vdot(X[:, 0], X[:, 1])) > 0.5
print("PASS: real spectrum, unimodular spectrum and orthogonality on random matrices, n = 1..7")
