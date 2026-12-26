import sympy as sp, random, numpy as np
random.seed(2)
def basis(B):
    """the inductive proof as an algorithm: columns = basis, orthogonal for B"""
    n=B.rows
    if n==0 or B==sp.zeros(n): return sp.eye(n)
    c=[sp.eye(n)[:,i] for i in range(n)]; c+=[c[i]+c[j] for i in range(n) for j in range(i)]
    v=next(w for w in c if (w.T*B*w)[0]!=0)
    if n==1: return v
    W=sp.Matrix.hstack(*((v.T*B).nullspace())); assert W.shape[1]==n-1
    return sp.Matrix.hstack(v,W*basis(W.T*B*W))
for _ in range(40):
    n=random.randint(1,5); r=random.randint(0,n)
    C=sp.Matrix(n,n,lambda i,j:random.randint(-2,2)); D=sp.diag(*[random.choice([1,-1]) if i<r else 0 for i in range(n)]); B=C.T*D*C
    if random.random()<.4: B=sp.Matrix(n,n,lambda i,j: 0 if i==j else B[min(i,j),max(i,j)])
    P=basis(B); E=P.T*B*P; assert P.det()!=0 and E.is_diagonal()
    d=[E[i,i] for i in range(n)]; w=np.linalg.eigvalsh(np.array(B,float))
    assert (sum(bool(a>0) for a in d),sum(bool(a<0) for a in d))==(int((w>1e-8).sum()),int((w<-1e-8).sum()))
print("40 random forms: construction works, (p,q) matches eigenvalue signs")
J=sp.diag(1,-1); P=sp.Matrix([[5,3],[3,5]])/4   # cosh s=5/4, sinh s=3/4
assert P.T*J*P==J; print("f1=(5/4,3/4), f2=(3/4,5/4) also diagonalises x1^2-x2^2; lines differ from the axes")
