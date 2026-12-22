"""q03: hermiticity, the expansion of ||(A+i lam B)psi||^2 and the inequalities, incl. degenerate cases."""
import numpy as np
rng = np.random.default_rng(3)
def herm(n):
    M = rng.normal(size=(n, n)) + 1j * rng.normal(size=(n, n)); return (M + M.conj().T) / 2
ev = lambda M, p: np.vdot(p, M @ p)
def check(A, B, p):
    n = len(p); I = np.eye(n); C = 1j * (A @ B - B @ A)
    assert np.allclose(C, C.conj().T)
    a, b, c = ev(A @ A, p).real, ev(B @ B, p).real, ev(C, p).real
    for lam in (-2.3, 0, .7, 5):
        assert np.isclose(np.linalg.norm((A + 1j * lam * B) @ p) ** 2, a + lam * c + lam ** 2 * b)
    assert a * b >= c * c / 4 - 1e-10
    A0, B0 = A - ev(A, p).real * I, B - ev(B, p).real * I
    assert np.allclose(A0 @ B0 - B0 @ A0, A @ B - B @ A)
    dA, dB = np.linalg.norm(A0 @ p), np.linalg.norm(B0 @ p)
    assert np.isclose(dA ** 2, a - ev(A, p).real ** 2)
    rhs = abs(ev(A @ B - B @ A, p)) / 2
    assert dA * dB >= rhs - 1e-10
    return dA * dB, rhs
for _ in range(500):
    n = rng.integers(2, 7); p = rng.normal(size=n) + 1j * rng.normal(size=n)
    check(herm(n), herm(n), p / np.linalg.norm(p))
# degenerate case <B^2>=0: B psi = 0
p = np.array([1, 0, 0], complex); B = herm(3); B[0, :] = 0; B[:, 0] = 0
l, r = check(herm(3), B, p); assert abs(r) < 1e-12
# equality: spin-1/2 up state with A=sx, B=sy
sx = np.array([[0, 1], [1, 0]], complex); sy = np.array([[0, -1j], [1j, 0]])
l, r = check(sx, sy, np.array([1, 0], complex)); assert np.isclose(l, 1) and np.isclose(r, 1)
print("expansion, both inequalities, <B^2>=0 case and an equality case verified")
print("PASS q03")
