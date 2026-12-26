import sympy as sp, random
random.seed(2)
rk=lambda M:M.rank()
for _ in range(60):
    m,n,r=random.randint(1,5),random.randint(1,5),random.randint(0,4)
    A=sp.zeros(m,n)
    for _ in range(r):
        A+=sp.Matrix(m,1,lambda i,j:random.randint(-2,2))*sp.Matrix(1,n,lambda i,j:random.randint(-2,2))
    L=sp.Matrix(m,m,lambda i,j:random.randint(-1,1)+(3 if i==j else 0)); G=L.T*L
    if L.det()==0: continue
    # basis of im T = col space; w -> <w,T.> has coordinates A^T G w in V*
    basis=A.columnspace()
    if basis:
        M=sp.Matrix.hstack(*[A.T*G*w for w in basis])
        assert rk(M)==len(basis)                       # injective
        assert rk(sp.Matrix.hstack(A.T,M))==rk(A.T)    # lands in im T*
    assert len(A.columnspace())==len(A.rowspace())
print("w -> <w,T.> injective im T -> im T* for random T, inner products; row rank = column rank: OK")
# canonicity: iota(Sv)(theta)=theta S v ; S** iota(v)(theta)=iota(v)(theta S)
for _ in range(20):
    n=3; S=sp.Matrix(n,n,lambda i,j:random.randint(-3,3)); v=sp.Matrix(n,1,lambda i,j:random.randint(-3,3))
    Sstar=S.T; Sss=Sstar.T   # matrices in dual, double dual bases; iota has matrix I
    assert Sss*v==S*v
print("iota S = S** iota in coordinates: OK")
