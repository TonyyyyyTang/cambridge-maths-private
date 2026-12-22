import sympy as sp
a,b,c,d,t=sp.symbols('a b c d t')
def E(k):
    M=sp.zeros(2,2); M[k//2,k%2]=1; return M
def rep(A):
    # column k = coordinates (row-major order E11,E12,E21,E22) of E_k*A
    return sp.Matrix.hstack(*[sp.Matrix(list(E(k)*A)) for k in range(4)])
A=sp.Matrix([[a,b],[c,d]]); R=rep(A)
assert R==sp.Matrix([[a,c,0,0],[b,d,0,0],[0,0,a,c],[0,0,b,d]])
assert R==sp.diag(A.T,A.T)
chi=lambda M:(t*sp.eye(M.shape[0])-M).det()
assert sp.expand(chi(R)-chi(A)**2)==0
def minpoly(M):
    n=M.shape[0]; P=[sp.eye(n)]
    while True:
        P.append(P[-1]*M)
        K=sp.Matrix.hstack(*[sp.Matrix(list(x)) for x in P]).nullspace()
        if K:
            v=K[0]/K[0][len(P)-1]
            return sp.Poly(sum(v[i]*t**i for i in range(len(P))),t)
I=sp.I
cases={'distinct':[[1,2],[3,4]],'jordan':[[2,1],[0,2]],'lower jordan':[[2,0],[5,2]],'scalar':[[3,0],[0,3]],
 'zero':[[0,0],[0,0]],'nilp':[[0,1],[0,0]],'complex':[[I,1],[2,-I]],'rotation':[[0,-1],[1,0]]}
for n,m in cases.items():
    M=sp.Matrix(m); p,q=minpoly(M),minpoly(rep(M))
    assert sp.expand(p.as_expr()-q.as_expr())==0,n
    print(n,sp.expand(q.as_expr()))
assert minpoly(sp.Matrix(cases['scalar'])).degree()==1
print("PASS: matrix diag(A^T,A^T), chi_rho=chi_A^2 symbolically, minimal polynomials agree in all cases")
