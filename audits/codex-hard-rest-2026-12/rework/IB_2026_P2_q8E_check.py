import sympy as sp, random
X=sp.Symbol('X'); random.seed(1)
def minpoly(M):
    n=M.rows
    if n==0: return sp.Poly(1,X,domain='QQ')
    P=[sp.eye(n)]
    for d in range(1,n+1):
        P.append(P[-1]*M)
        N=sp.Matrix.hstack(*[p.reshape(n*n,1) for p in P]).nullspace()
        if N: return sp.Poly(sum(N[0][i]*X**i for i in range(d+1)),X,domain='QQ').monic()
strict=[0,0]
for _ in range(120):
    n=random.randint(2,5);k=random.randint(1,n-1)
    M=sp.Matrix(n,n,lambda i,j:0 if (i>=k and j<k) else (random.choice([0,1]) if i==j else (random.choice([0,0,1]) if j>i else 0)))
    m,p,q=minpoly(M),minpoly(M[:k,:k]),minpoly(M[k:,k:]); l=sp.lcm(p,q)
    assert sp.rem(m,l).is_zero and sp.rem(p*q,m).is_zero
    strict[0]+= m!=l.monic(); strict[1]+= m!=(p*q)
print('divisibility holds in 120 cases; m!=lcm:',strict[0],' m!=product:',strict[1])
J=sp.Matrix([[0,1],[0,0]]); assert minpoly(J)==sp.Poly(X**2,X,domain='QQ') and not J.is_diagonalizable()
assert minpoly(sp.eye(2))==sp.Poly(X-1,X,domain='QQ'); print('examples OK')
# (b),(c): commuting family in a hidden basis; the algorithm of the proof recovers a common eigenbasis
S=sp.Matrix([[1,2,0,1],[0,1,1,0],[1,0,1,1],[0,1,0,1]]); assert S.det()!=0
D=[(1,1,2,2),(3,3,3,5),(0,4,0,0),(7,1,2,2)]
A=[S*sp.diag(*d)*S.inv() for d in D]
def common(A,B):          # B: columns span a stable subspace
    if not A: return [B[:,i] for i in range(B.cols)]
    a=A[-1]; R=(B.T*B).inv()*B.T*a*B; out=[]
    for lam,_,vs in R.eigenvects(): out+=common(A[:-1],B*sp.Matrix.hstack(*vs))
    return out
Q=sp.Matrix.hstack(*common(A,sp.eye(4))); assert Q.det()!=0
assert all((Q.inv()*a*Q).is_diagonal() for a in A); print('common eigenbasis found; OK')
