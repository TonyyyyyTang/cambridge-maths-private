import sympy as sp, random
random.seed(9)
P,Q,R=[sp.MatrixSymbol(s,2,2).as_explicit() for s in 'PQR']; I=sp.eye(2); Z=sp.zeros(2)
blk=lambda a,b,c,d: sp.Matrix(sp.BlockMatrix([[a,b],[c,d]]))
L=blk(-I,P,Z,I); C=blk(I,-R,Z,I)
D=(L*blk(P*Q,Z,Q,Q*R)*C-blk(Z,P*Q*R,Q,Z)).expand()
assert D==sp.zeros(4) and L.det()==1 and C.det()==1
print("symbolic identity L*M1*C = M2, det L = det C = 1: ok (n=2)")
def rnd(n):
    r=random.randint(0,n)
    f=lambda a,b: sp.Matrix(a,b,lambda i,j:random.randint(-2,2)) if a and b else sp.zeros(a,b)
    return f(n,r)*f(r,n) if r else sp.zeros(n)
strict=eq=0
for _ in range(250):
    n=random.randint(1,4); P,Q,R=rnd(n),rnd(n),rnd(n); Z=sp.zeros(n)
    m1,m2=blk(P*Q,Z,Q,Q*R),blk(Z,P*Q*R,Q,Z)
    a,b=(P*Q).rank()+(Q*R).rank(),Q.rank()+(P*Q*R).rank()
    assert m1.rank()==m2.rank()==b and a<=b
    assert P.rank()==P.T.rank()
    strict+=a<b; eq+=a==b
print("250 random triples: ranks agree, inequality holds; strict",strict,"equal",eq)
print("ALL PASSED")
