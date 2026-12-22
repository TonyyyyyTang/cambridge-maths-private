import random
import sympy as sp
random.seed(2)
rm = lambda n, m: sp.Matrix(n, m, lambda i, j: random.randint(-3, 3))
for trial in range(15):
    n = random.randint(1, 4)
    P = rm(n, n)
    while P.det() == 0: P = rm(n, n)
    G = P.T*P                                  # Gram matrix of an inner product
    assert G.is_positive_definite
    # (a)(i): phi has matrix G in basis/dual basis; dual basis rows = P^-1
    assert G.det() != 0 and P.inv()*P == sp.eye(n)
    # (a)(iii): <u,Tv> = <T*u,v>  <=>  T* = G^-1 T^t G ; unique solution
    T = rm(n, n)
    X = sp.Matrix(n, n, sp.symbols('x:%d' % (n*n)))
    sol = sp.linsolve(list(X.T*G - G*T), list(X))
    assert len(sol) == 1 and not next(iter(sol)).free_symbols
    assert sp.Matrix(n, n, next(iter(sol))) == G.inv()*T.T*G
    # orthonormal-basis formula: T*u = sum <u,T e_i> e_i, with e_i = columns of P^-1
    E = P.inv(); assert E.T*G*E == sp.eye(n)
    assert E*(G*T*E).T == G.inv()*T.T*G
    # (b)(i): T = Q D Q^-1, eigenbasis = columns of Q, Gram matrix Q^-T Q^-1
    Q = P; D = sp.diag(*[random.randint(-2, 2) for _ in range(n)])
    T = Q*D*Q.inv(); H = Q.inv().T*Q.inv()
    assert H.is_positive_definite and H == H.T and H*T == T.T*H
    # (b)(ii): U spanned by combinations inside eigenspaces; U^perp invariant
    k = random.randint(0, n)
    U = Q[:, :k]
    perp = sp.Matrix.hstack(*(U.T*H).nullspace()) if k and k < n else (sp.eye(n) if k == 0 else sp.zeros(n, 0))
    assert perp.shape[1] == n - k
    if 0 < k < n:
        assert U.T*H*T*perp == sp.zeros(k, n - k)
        assert sp.Matrix.hstack(U, perp).rank() == n
# self-adjointness matters: Jordan block, U = <e1> has no invariant complement
J = sp.Matrix([[0, 1], [0, 0]])
c = sp.symbols('c')
w = sp.Matrix([c, 1])                          # every complement of <e1> is <(c,1)>
assert sp.Matrix.hstack(J*w, w).det() == 1     # never invariant
print("PASS: phi, adjoint existence/uniqueness, self-adjointness, invariant complements verified")
