from itertools import product
import numpy as np
rng = np.random.default_rng(12)
# exhaustive over entries in {-1,0,1}, n = 1,2,3, k = 1
mx = {}
for n in (1, 2, 3):
    M = np.array(list(product((-1, 0, 1), repeat=n*n)), float).reshape(-1, n, n)
    d = np.abs(np.linalg.det(M)); mx[n] = round(d.max())
    assert (d <= n**(n/2) + 1e-9).all()
assert mx == {1: 1, 2: 2, 3: 4}
# random matrices, various k; also the steps |det| = prod|r_jj| and |r_jj| <= |a_j| <= k sqrt n
for _ in range(3000):
    n = int(rng.integers(1, 8)); k = float(rng.uniform(.1, 5))
    A = rng.uniform(-k, k, (n, n)); R = np.linalg.qr(A)[1]
    d = abs(np.linalg.det(A)); c = np.linalg.norm(A, axis=0)
    assert np.isclose(d, np.prod(np.abs(np.diag(R))))
    assert (np.abs(np.diag(R)) <= c + 1e-9).all() and (c <= k*n**.5 + 1e-9).all()
    assert d <= k**n * n**(n/2) * (1 + 1e-9)
# equality for k times Sylvester-Hadamard matrices
H = np.array([[1.]])
for _ in range(4):
    n = len(H)
    assert np.isclose(abs(np.linalg.det(3*H)), 3.**n * n**(n/2))
    H = np.block([[H, H], [H, -H]])
print("PASS IB/linear-algebra/sheet-4/q12: exhaustive n<=3, random n<=7, QR steps, equality at n=1,2,4,8")
