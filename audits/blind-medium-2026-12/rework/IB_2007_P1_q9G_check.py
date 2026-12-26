"""Random nonsingular forms vanishing on an m-dim subspace of R^{2m}: inertia must be (m,m)."""
import numpy as np
rng = np.random.default_rng(4)
for m in range(1, 7):
    for _ in range(200):
        B = rng.normal(size=(m, m)); C = rng.normal(size=(m, m)); C = C+C.T
        A = np.block([[np.zeros((m, m)), B], [B.T, C]])   # vanishes on the first m coordinates
        S = rng.normal(size=(2*m, 2*m)); A = S.T@A@S       # arbitrary basis
        e = np.linalg.eigvalsh(A); assert (e > 0).sum() == m == (e < 0).sum()
# law of inertia: congruence preserves (p,q)
for _ in range(500):
    n = rng.integers(1, 7); p = rng.integers(0, n+1); q = rng.integers(0, n-p+1)
    D = np.diag([1.]*p+[-1.]*q+[0.]*(n-p-q)); S = rng.normal(size=(n, n))
    e = np.linalg.eigvalsh(S.T@D@S); tol = 1e-9*max(1, abs(e).max())
    assert (e > tol).sum() == p and (e < -tol).sum() == q
# singular forms can have non-zero signature, so non-singularity is used
e = np.linalg.eigvalsh(np.diag([1., 0.])); assert (e > 0).sum()-(e < 0).sum() == 1
print("OK: signature 0 in all nonsingular cases")
