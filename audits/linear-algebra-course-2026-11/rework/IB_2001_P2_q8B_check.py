"""phi_i(u,v)=u^T M_i v; alpha has matrix M1^{-1} M2. Exact checks over Q and brute force over F_2."""
from itertools import product
import random
from sympy import Matrix, symbols, expand
random.seed(1)
def rand(n, sym):
    while True:
        M = Matrix(n, n, lambda i, j: random.randint(-4, 4))
        if sym: M = M + M.T
        if M.det() != 0: return M
for n in (1, 2, 3, 4):
    u = Matrix(symbols(f'u0:{n}')); v = Matrix(symbols(f'v0:{n}'))
    for sym in (False, True):
        for _ in range(4):
            M1, M2 = rand(n, sym), rand(n, sym)
            a = M1.inv() * M2
            assert a.det() != 0
            assert expand((u.T*M2*v)[0] - (u.T*M1*(a*v))[0]) == 0
            if sym:
                assert expand((u.T*M1*(a*v))[0] - ((a*u).T*M1*v)[0]) == 0
                assert M1.inv()*a.T*M1 == a        # adjoint w.r.t. phi_1
# the symmetry hypothesis matters: phi_1 symmetric, phi_2 not
M1, M2 = Matrix.eye(2), Matrix([[1, 1], [0, 1]])
a = M1.inv()*M2
assert a.T != a
# characteristic 2, n=2: existence, uniqueness, invertibility, self-adjointness by exhaustion
mats = [((p, q), (r, s)) for p, q, r, s in product((0, 1), repeat=4)]
mul = lambda A, B: tuple(tuple(sum(A[i][k]*B[k][j] for k in range(2)) % 2 for j in range(2)) for i in range(2))
T = lambda A: tuple(zip(*A))
inv = [A for A in mats if (A[0][0]*A[1][1]-A[0][1]*A[1][0]) % 2]
assert len(inv) == 6
for A1 in inv:
    for A2 in inv:
        sols = [X for X in mats if mul(A1, X) == A2]
        assert len(sols) == 1 and sols[0] in inv
        if T(A1) == A1 and T(A2) == A2:
            assert mul(T(sols[0]), A1) == mul(A1, sols[0])
print("PASS IB/2001/P2/q8B: alpha=M1^-1 M2 exists, unique, invertible, self-adjoint in the symmetric case (Q and F_2)")
