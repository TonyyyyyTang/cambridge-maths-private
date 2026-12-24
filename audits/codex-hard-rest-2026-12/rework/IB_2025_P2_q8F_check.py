import sympy as sp, random
random.seed(3)
a,x=sp.symbols('a x'); J=lambda m,l:sp.Matrix(m,m,lambda i,j:l if i==j else (1 if j==i+1 else 0))
c=sp.symbols('c0:6'); p=sum(c[i]*x**i for i in range(6))
P2=sum((c[i]*J(2,a)**i for i in range(6)),sp.zeros(2)); pa=p.subs(x,a)
assert sp.simplify(P2-sp.Matrix([[pa,sp.diff(pa,a)],[0,pa]]))==sp.zeros(2)
def rev(m): return sp.Matrix(m,m,lambda i,j:int(i+j==m-1))
tests=[[(3,2),(1,2),(2,0)],[(2,0),(2,0)],[(1,1),(1,1),(1,3)],[(4,sp.I)],[(2,1+sp.I),(1,1+sp.I),(2,-1)]]
for t in tests:
    B=sp.diag(*[J(m,l) for m,l in t]); S=sp.diag(*[rev(m) for m,_ in t]); n=B.rows
    while True:
        P=sp.Matrix(n,n,lambda i,j:random.randint(-2,2)+(sp.I*random.randint(-1,1)))
        if sp.expand(P.det())!=0: break
    e1=lambda e:sp.simplify(sp.expand_complex(e)); ex=lambda M:M.applyfunc(e1) if hasattr(M,'applyfunc') else e1(M)
    Q=ex(P.inv()); A=ex(P*B*Q)
    C=ex(P*S*P.T); D=ex(Q.T*S*B*Q)
    assert C==C.T and D==D.T and ex(C*D-A)==sp.zeros(n) and ex(C.det())!=0
    # A^T ~ B : explicit intertwiner and rank data
    X=Q.T*S; assert ex(A.T*X-X*B)==sp.zeros(n) and ex(X.det())!=0
    eq=True
    for l in {l for _,l in t}:
        M=ex(A-l*sp.eye(n)); eq&=(M.rank(simplify=True)==ex(M*M).rank(simplify=True))
    assert eq==all(m==1 for m,_ in t)
    print(t,"diagonalisable" if eq else "not diagonalisable","factorisation ok")
