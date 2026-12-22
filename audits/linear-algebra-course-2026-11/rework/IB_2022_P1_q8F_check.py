"""Real normal form of a skew-symmetric matrix, built by the construction in the proof."""
import numpy as np, sympy as sp
rng = np.random.default_rng(1)
def canon(A, tol=1e-9):
    n = len(A)
    ev, U = np.linalg.eigh(-1j*A)               # A = i*(Hermitian): orthonormal eigenvectors, A u = i ev u
    assert np.allclose(A@U, U*(1j*ev)) and np.allclose(U.conj().T@U, np.eye(n))
    assert np.allclose(A.conj().T@U, U*np.conj(1j*ev))    # adjoint has conjugate eigenvalues
    cols, lam = [], []
    for k in range(n):
        if ev[k] > tol:
            x, y = np.sqrt(2)*U[:, k].real, np.sqrt(2)*U[:, k].imag
            assert np.allclose(A@x, -ev[k]*y) and np.allclose(A@y, ev[k]*x)
            cols += [x, y]; lam.append(ev[k])
    _, s, Vt = np.linalg.svd(A)                 # real orthonormal basis of the kernel
    r = int((s > tol).sum()); assert r == 2*len(lam)
    cols += list(Vt[r:])
    R = np.array(cols).T
    D = np.zeros((n, n))
    for j, l in enumerate(lam):
        D[2*j, 2*j+1], D[2*j+1, 2*j] = l, -l
    assert np.allclose(R.T@R, np.eye(n)) and np.allclose(R.T@A@R, D)
    return lam
cnt = 0
for n in range(1, 9):
    for _ in range(20):
        M = rng.normal(size=(n, n)); canon(M-M.T); cnt += 1
        P = np.linalg.qr(rng.normal(size=(n, n)))[0]        # repeated eigenvalues and a kernel
        D = np.zeros((n, n))
        for j in range(n//3):
            D[2*j, 2*j+1], D[2*j+1, 2*j] = 2, -2
        assert np.allclose(canon(P@D@P.T), 2); cnt += 1
    assert canon(np.zeros((n, n))) == []
# x^T A x = 0 exactly, so a real eigenvalue is 0
a, b, c, p, q, r = sp.symbols("a b c p q r", real=True)
A = sp.Matrix([[0, a, b], [-a, 0, c], [-b, -c, 0]]); x = sp.Matrix([p, q, r])
assert sp.expand((x.T*A*x)[0]) == 0
t = sp.symbols("t")
assert sp.expand(A.charpoly(t).as_expr() - t*(t**2+a**2+b**2+c**2)) == 0
print(f"PASS: canonical form constructed for {cnt} skew matrices (n=1..8, repeated and zero eigenvalues) and zero matrices")
