import sympy as sp, random
X=sp.Symbol('X'); random.seed(1)
def minpoly(A):
    n=A.shape[0]; P=[sp.eye(n)]
    while True:
        M=sp.Matrix.hstack(*[p.reshape(n*n,1) for p in P]); N=M.nullspace()
        if N:
            v=N[0]; return sp.Poly(sum(v[i]*X**i for i in range(len(P))),X).monic()
        P.append(P[-1]*A)
def rnd(a,b): return sp.Matrix(a,b,lambda i,j:random.randint(-1,1))
for _ in range(60):
    k=random.randint(1,2); l=random.randint(1,2)
    B,C,D=rnd(k,k),rnd(k,l),rnd(l,l)
    A=sp.Matrix(sp.BlockMatrix([[B,C],[sp.zeros(l,k),D]]))   # W = first k coordinates, invariant
    mA,mB=minpoly(A),minpoly(B)
    assert mA.degree()<=(k+l)**2 and sp.rem(mA,mB).is_zero
    # same distinct roots as the characteristic polynomial (eigenvalues over C)
    rad=lambda p: sp.quo(p,sp.gcd(p,p.diff())).monic()
    assert rad(mA)==rad(sp.Poly(A.charpoly(X).as_expr(),X))
print("60 random block matrices: roots = eigenvalues, m_beta | m_alpha")
A=sp.diag(0,1,1); print("example:",minpoly(A).as_expr(),minpoly(A[:2,:2]).as_expr())
assert minpoly(A).as_expr()==minpoly(A[:2,:2]).as_expr()==X**2-X
