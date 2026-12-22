from itertools import product, combinations
from sympy import Matrix, eye, zeros, ones
def E(n, i, j):
    M = zeros(n, n); M[i, j] = 1; return M
for n in range(1, 6):               # the proposed basis
    B = [eye(n) + E(n, i, j) for i in range(n) for j in range(n)]
    assert len(B) == n*n
    assert all(b.det() == (2 if k//n == k % n else 1) for k, b in enumerate(B))
    assert Matrix([list(b) for b in B]).rank() == n*n
for n in range(1, 9):               # extremal example
    A = ones(n, n)
    for i in range(1, n): A[i, i] = 0
    assert sum(A) == n*n - n + 1 and A.det() == (-1)**(n-1) and A.rank() == n
def det(M):
    if len(M) == 1: return M[0][0]
    return sum((-1)**j*M[0][j]*det([r[:j]+r[j+1:] for r in M[1:]]) for j in range(len(M)) if M[0][j])
for n in range(1, 5):               # exhaustive maximum c_n
    best = max(sum(e) for e in product((0, 1), repeat=n*n)
               if det([list(e[i*n:(i+1)*n]) for i in range(n)]) != 0)
    assert best == n*n - n + 1
n = 5                               # at most n-2 zeros => singular
for z in range(n-1):
    for pos in combinations(range(n*n), z):
        M = [[0 if i*n+j in pos else 1 for j in range(n)] for i in range(n)]
        assert det(M) == 0
print("PASS IB/2020/P1/q8F: basis {I+E_ij} for n<=5; c_n=n^2-n+1 exhaustively for n<=4; example det (-1)^(n-1) for n<=8")
