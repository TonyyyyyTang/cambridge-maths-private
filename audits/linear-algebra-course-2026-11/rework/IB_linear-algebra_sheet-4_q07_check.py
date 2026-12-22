import numpy as np
import sympy as sp

rng = np.random.default_rng(7)

def proot(P):
    w, U = np.linalg.eigh(P)
    assert w.min() > 0
    return (U * np.sqrt(w)) @ U.conj().T

n_tests = 0
for cplx in (False, True):
    for n in range(1, 7):
        for _ in range(20):
            A = rng.normal(size=(n, n)) + (1j*rng.normal(size=(n, n)) if cplx else 0)
            if np.linalg.cond(A) > 1e3:
                continue
            P = A.conj().T @ A
            g = proot(P)
            assert np.allclose(g, g.conj().T) and np.linalg.eigvalsh(g).min() > 0
            assert np.allclose(g @ g, P)
            b = A @ np.linalg.inv(g)
            assert np.allclose(b.conj().T @ b, np.eye(n), atol=1e-7)
            assert np.allclose(b @ g, A)
            # uniqueness: starting from a positive definite g, the root of g^2 is g again
            assert np.allclose(proot(g @ g), g, atol=1e-7)
            n_tests += 1
assert n_tests > 150

# exact example with a repeated eigenvalue
U = sp.Matrix([[1,2,2],[2,1,-2],[2,-2,1]])/3
assert U*U.T == sp.eye(3)
G = U*sp.diag(2,2,5)*U.T
assert G.T == G and (G*G - U*sp.diag(4,4,25)*U.T) == sp.zeros(3)
# without positivity the root is not unique
H = U*sp.diag(2,-2,5)*U.T
assert H != G and H*H == G*G
print(f"PASS: {n_tests} real/complex polar factorisations and square roots verified, plus exact example")
