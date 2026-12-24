import sympy as sp, random
random.seed(2); t=sp.symbols('t')
def ev(p,M):
    R=sp.zeros(*M.shape)
    for c in sp.Poly(p,t).all_coeffs(): R=R*M+c*sp.eye(M.shape[0])
    return R
def krylov(M,x,m): return sp.Matrix.hstack(*[M**k*x for k in range(m)])
# (ii) companion determinant, symbolic
for n in range(1,6):
    a=sp.symbols('a0:%d'%n); A=sp.zeros(n)
    for k in range(n-1): A[k+1,k]=1
    for i in range(n): A[i,n-1]=a[i]
    assert sp.expand((t*sp.eye(n)-A).det(method='berkowitz')-(t**n-sum(a[j]*t**j for j in range(n))))==0
print("(ii) companion determinant ok")
# (i) T^n x lies in span(x..T^{n-1}x), including rank-deficient T and x=0
for _ in range(60):
    n=random.randint(1,5); M=sp.Matrix(n,n,lambda i,j:random.choice([0,0,1,-1,2])); x=sp.Matrix(n,1,lambda i,j:random.choice([0,0,1]))
    assert krylov(M,x,n).rank()==krylov(M,x,n+1).rank()
print("(i) ok")
# (iv) block step: chi_M=chi_A chi_C and chi_A(M)chi_C(M)=0 with the claimed zero blocks
for _ in range(25):
    k=random.randint(1,3); m=random.randint(1,3); r=lambda a,b: sp.Matrix(a,b,lambda i,j:random.randint(-3,3))
    A,B,C=r(k,k),r(k,m),r(m,m); M=sp.Matrix(sp.BlockMatrix([[A,B],[sp.zeros(m,k),C]]))
    cA,cC=[sp.expand((t*sp.eye(Q.shape[0])-Q).det(method='berkowitz')) for Q in (A,C)]
    cM=sp.expand((t*sp.eye(k+m)-M).det(method='berkowitz'))
    assert sp.expand(cM-cA*cC)==0
    P,Q=ev(cA,M),ev(cC,M)
    assert P[:,:k]==sp.zeros(k+m,k) and Q[k:,:]==sp.zeros(m,k+m) and P*Q==sp.zeros(k+m)
print("(iii)/(iv) ok")
