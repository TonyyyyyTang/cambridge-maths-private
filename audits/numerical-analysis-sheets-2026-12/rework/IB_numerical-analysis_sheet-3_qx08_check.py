"""Audit check: Givens counts for QR with leading zeros, and the arrow matrix."""
import itertools
import numpy as np

def givens(M, Q, p, q, col):
    """Rotate rows p<q so that M[q,col]=0; accumulate Q so that Q@M is invariant."""
    a, b = M[p, col], M[q, col]
    r = np.hypot(a, b)
    c, s = (1.0, 0.0) if r == 0 else (a/r, b/r)
    G = np.array([[c, s], [-s, c]])
    M[[p, q]] = G @ M[[p, q]]
    Q[:, [p, q]] = Q[:, [p, q]] @ G.T
    M[q, col] = 0.0          # exact by construction

def lead(A):
    n = len(A); k = []
    for i in range(n):
        z = 0
        while z < i and A[i, z] == 0: z += 1
        k.append(z)
    return k

def rowwise(A):
    n = len(A); M = A.copy(); Q = np.eye(n); cnt = 0; k = lead(A)
    for i in range(1, n):
        for j in range(k[i], i):
            givens(M, Q, j, i, j); cnt += 1
    return Q, M, cnt, k

def ok(A, Q, R):
    n = len(A)
    return (np.allclose(Q @ R, A) and np.allclose(Q.T @ Q, np.eye(n))
            and np.all(np.tril(R, -1) == 0))

rng = np.random.default_rng(8)
# every pattern of leading zeros k(i) in 0..i-1, n<=6, with some further random zeros
tot = 0
for n in range(1, 7):
    for ks in itertools.product(*[range(i+1) for i in range(n)]):
        A = rng.integers(-4, 5, (n, n)).astype(float)
        for i, z in enumerate(ks): A[i, :z] = 0
        Q, R, cnt, k = rowwise(A)
        assert cnt == n*(n-1)//2 - sum(k) and ok(A, Q, R)
        tot += 1
print("part 1: all", tot, "leading-zero patterns with n<=6 pass")

for n in range(2, 15):
    for trial in range(30):
        A = np.triu(rng.normal(size=(n, n))); A[:, 0] = rng.normal(size=n)
        if trial % 3 == 1: A[rng.integers(0, n), 0] = 0
        if trial % 3 == 2: A[rng.integers(0, n), rng.integers(0, n)] *= 0
        M = A.copy(); Q1 = np.eye(n); c1 = 0
        for i in range(n-1, 1, -1):        # rows n,...,3 against the row above
            givens(M, Q1, i-1, i, 0); c1 += 1
        assert c1 == n-2 and np.all(np.tril(M, -2) == 0)
        Q2, R, c2, k = rowwise(M)
        assert c2 <= n-1 and c1 + c2 <= 2*n-3 and ok(A, Q1 @ Q2, R)
        if trial % 3 == 0: assert c1 + c2 == 2*n-3
print("part 2: arrow matrices n=2..14 pass, count 2n-3 for generic entries")

# hint: the choice of rotations matters: use row 2 every time instead of the row above
n = 5; A = np.triu(rng.normal(size=(n, n))); A[:, 0] = rng.normal(size=n)
M = A.copy(); Q = np.eye(n)
for i in range(2, n): givens(M, Q, 1, i, 0)   # all against row 2
print("n=5, eliminating against row 2 instead: k =", lead(M), "needs", n*(n-1)//2 - sum(lead(M)), "more (vs 4)")
