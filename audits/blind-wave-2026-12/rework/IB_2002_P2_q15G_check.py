import sympy as sp, random
random.seed(1)
def J(l,k): return sp.Matrix(k,k,lambda i,j: l if i==j else (1 if j==i+1 else 0))
def inv(n):
    while True:
        P=sp.Matrix(n,n,lambda i,j: random.randint(-2,2))
        if P.det()!=0: return P
for blocks in ([(2,2),(2,1),(-1,3)],[(1,3),(1,2)],[(sp.I,2),(3,2)],[(5,1),(7,1)]):
    JJ=sp.diag(*[J(*b) for b in blocks]); n=JJ.rows; P=inv(n); Pi=P.inv()
    T=(Pi*JJ*P).applyfunc(sp.expand)
    D0=sp.diag(*[JJ[i,i] for i in range(n)]); N=JJ-D0
    assert D0*N==N*D0 and all(N[i,j]==0 for i in range(n) for j in range(i+1))
    D=(Pi*D0*P).applyfunc(sp.expand); U=(D.inv()*T).applyfunc(lambda e: sp.nsimplify(sp.simplify(e)))
    z=sp.zeros(n)
    assert ((U-sp.eye(n))**n).applyfunc(sp.simplify)==z
    assert (D*U-T).applyfunc(sp.simplify)==z and (U*D-T).applyfunc(sp.simplify)==z
    x=sp.symbols('x'); assert sp.expand(U.charpoly(x).as_expr()-(x-1)**n)==0
    assert D.is_diagonalizable()
    print(blocks,"OK")
print("ALL OK")
