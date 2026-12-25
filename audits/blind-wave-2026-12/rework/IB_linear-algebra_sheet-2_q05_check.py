import sympy as sp, random
random.seed(3)
def indep_vec(A):
    n=A.rows; E=[sp.eye(n)[:,i] for i in range(n)]
    for v in E+[E[i]+E[j] for i in range(n) for j in range(i)]:
        if sp.Matrix.hstack(v,A*v).rank()==2: return v
def basis(A):
    n=A.rows
    if A==sp.zeros(n): return sp.eye(n)
    v=indep_vec(A); assert v is not None
    cols=[v,A*v]
    for i in range(n):
        t=cols+[sp.eye(n)[:,i]]
        if len(cols)<n and sp.Matrix.hstack(*t).rank()==len(t): cols=t
    P=sp.Matrix.hstack(*cols); B=P.inv()*A*P
    assert B[0,0]==0 and B[1:,1:].trace()==0
    return P*sp.diag(sp.eye(1),basis(B[1:,1:]))
cases=[sp.diag(1,-1),sp.diag(1,1,-2),sp.diag(1,1,1,-3),sp.Matrix([[0,1],[0,0]]),sp.zeros(3),sp.zeros(1)]
for _ in range(40):
    n=random.randint(2,5); A=sp.Matrix(n,n,lambda i,j:random.randint(-3,3)); A[n-1,n-1]-=A.trace(); cases.append(A)
for A in cases:
    n=A.rows; P=basis(A); assert P.det()!=0
    Z=P.inv()*A*P; assert all(Z[i,i]==0 for i in range(n))
    D=sp.diag(*range(1,n+1)); C=sp.Matrix(n,n,lambda i,j:0 if i==j else Z[i,j]/sp.Integer(i-j))
    b,c=P*D*P.inv(),P*C*P.inv(); assert (b*c-c*b-A).applyfunc(sp.simplify)==sp.zeros(n)
print(len(cases),'exact trace-zero matrices: zero-diagonal basis found and A=bc-cb verified')
