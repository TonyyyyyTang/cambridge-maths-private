import random
from sympy import Matrix, eye, diag, zeros, symbols, Poly
random.seed(3); seen_zero = 0
def minimal(A):
    for k in range(1, A.cols+1):
        N = A[:, :k].nullspace()
        if N: return k, N
for t in range(300):
    m = random.randint(1, 4); n = m + random.randint(1, 2)
    A = Matrix(m, n, lambda i, j: random.choice([-2, -1, 0, 0, 1, 2]))
    if any(A[:, j].is_zero_matrix for j in range(n)): continue
    k, N = minimal(A); assert len(N) == 1 and k >= 2                 # (a)
    b = N[0]; supp = [j for j in range(k) if b[j] != 0]
    assert b[k-1] != 0 and len(supp) >= 2
    seen_zero += len(supp) < k
    # solutions lambda of A_k diag(b) lambda = 0 : constant on supp(b), so never all distinct
    for v in (A[:, :k]*diag(*b)).nullspace(): assert len({v[j] for j in supp}) == 1
assert seen_zero > 0
# zero column: conclusion of (b) fails, so the hypothesis is needed
Z = Matrix([[0, 1, 1]]); k, N = minimal(Z); assert k == 1 and (Z[:, :1]*diag(5)*N[0]).is_zero_matrix
# (c),(d): v_i = sum c_ij w_j. dependence <=> det(C + lam I) = 0, degree m, leading coefficient 1
lam = symbols('lam')
for m in range(1, 5):
    for _ in range(5):
        C = Matrix(m, m, lambda i, j: random.randint(-3, 3)); W = Matrix(m, m, lambda i, j: random.randint(-3, 3))
        if C.det() == 0 or W.det() == 0: continue
        V = C*W; p = Poly((V+lam*W).det(), lam)
        assert p.degree() == m and p.LC() == W.det()
        assert p.as_expr().expand() == (W.det()*(C+lam*eye(m)).det()).expand()
    # bound m attained: v_i = i w_i
    D = diag(*range(1, m+1)); assert sum((D-i*eye(m)).det() == 0 for i in range(1, m+3)) == m
print("OK: kernels with zero entries seen", seen_zero)
