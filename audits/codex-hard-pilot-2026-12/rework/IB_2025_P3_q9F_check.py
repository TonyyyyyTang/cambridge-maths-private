import sympy as sp, random
x=sp.symbols('x'); random.seed(1)
def peval(coeffs,M):  # coeffs low->high
    R=sp.zeros(*M.shape); P=sp.eye(M.shape[0])
    for c in coeffs: R+=c*P; P=P*M
    return R
def minpoly(M):
    n=M.shape[0]; pw=[sp.eye(n)]
    for d in range(1,n+1):
        pw.append(pw[-1]*M)
        A=sp.Matrix.hstack(*[p.reshape(n*n,1) for p in pw])
        ns=A.nullspace()
        if ns:
            v=ns[0]; return [sp.simplify(c/v[d]) for c in v]
def comp(c):
    n=len(c); M=sp.zeros(n)
    for k in range(n-1): M[k+1,k]=1
    for i in range(n): M[i,n-1]=c[i]
    return M
# (b) minimal polynomial computed from linear dependence of powers
for n in range(1,6):
    for _ in range(4):
        c=[random.randint(-3,3) for _ in range(n)]
        S=sp.eye(n)
        while True:
            S=sp.Matrix(n,n,lambda i,j:random.randint(-2,2))
            if S.det()!=0: break
        assert minpoly(S*comp(c)*S.inv())==[-a for a in c]+[1]
print("(b) ok")
# (c) Jordan block conjugated; cyclic basis from random v; matrix in the basis b_k=phi^(k-1)v
for n in range(1,6):
    for al in (0,2,-1,sp.I):
        J=sp.Matrix(n,n,lambda i,j: al if i==j else (1 if j==i+1 else 0))
        while True:
            S=sp.Matrix(n,n,lambda i,j:random.randint(-2,2))
            if S.det()!=0: break
        F=(S*J*S.inv()).applyfunc(sp.expand)
        N=F-al*sp.eye(n)
        while True:
            v=sp.Matrix(n,1,lambda i,j:random.randint(-3,3))
            if (N**(n-1)*v).applyfunc(sp.expand)!=sp.zeros(n,1): break
        B=sp.Matrix.hstack(*[(F**k*v).applyfunc(sp.expand) for k in range(n)])
        assert sp.expand(B.det())!=0
        c=[-sp.binomial(n,j-1)*(-al)**(n-j+1) for j in range(1,n+1)]
        assert (F*B-B*comp(c)).applyfunc(sp.expand)==sp.zeros(n)
print("(c) matrix ok")
# (c) any block sum of proper invariant pieces with sole eigenvalue al has minpoly degree < n
for n in range(2,6):
    for d in range(1,n):
        U=lambda m: sp.Matrix(m,m,lambda i,j: 2 if i==j else (random.randint(-2,2) if j>i else 0))
        assert len(minpoly(sp.diag(U(d),U(n-d))))-1<n
print("(c) indecomposability ok")
