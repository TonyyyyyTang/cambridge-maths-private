"""Checks: maximal null-subspace dimension over GF(p)-free real tests, and the diagonal-basis criterion for x^2-y^2."""
import itertools, random
import numpy as np, sympy as sp
rng=np.random.default_rng(1); random.seed(1)
def null_dim(p,q,n): return n-p-q+min(p,q)
# (1) explicit null subspace of the claimed dimension for random congruent forms, and invariance of p,q
for n in range(1,6):
    for p in range(n+1):
        for q in range(n+1-p):
            D=np.diag([1.]*p+[-1.]*q+[0.]*(n-p-q)); P=rng.normal(size=(n,n))
            A=P.T@D@P; w=np.linalg.eigvalsh(A)
            assert (w>1e-9).sum()==p and (w<-1e-9).sum()==q
            vs=[np.eye(n)[i]+np.eye(n)[p+i] for i in range(min(p,q))]+[np.eye(n)[j] for j in range(p+q,n)]
            r,s=p+q,p-q
            assert 2*len(vs)==2*n-r-abs(s)
            if vs:
                W=np.linalg.solve(P,np.array(vs).T)
                assert np.linalg.matrix_rank(W)==len(vs) and np.allclose(W.T@A@W,0,atol=1e-7)
# (2) upper bound: a subspace one dimension bigger is never null (random search: Gram matrix of a random and of an optimised subspace)
from scipy.optimize import minimize
for p,q,z in [(1,1,1),(2,1,0),(1,2,1),(2,2,0),(3,1,0)]:
    n=p+q+z; D=np.diag([1.]*p+[-1.]*q+[0.]*z)
    def best(d):
        def F(x):
            Q,_=np.linalg.qr(x.reshape(n,d)); return ((Q.T@D@Q)**2).sum()
        return min(minimize(F,rng.normal(size=n*d)).fun for _ in range(12))
    d=null_dim(p,q,n)
    assert best(d)<1e-8 and best(d+1)>1e-2,(p,q,z,best(d),best(d+1))
# (3) x^2-y^2: brute force over integer bases with entries in {-2..2}
B=sp.diag(1,-1,0); vec=[v for v in itertools.product(range(-2,3),repeat=3) if any(v)]
bil=lambda u,v:u[0]*v[0]-u[1]*v[1]
det=lambda a,b,c:a[0]*(b[1]*c[2]-b[2]*c[1])-a[1]*(b[0]*c[2]-b[2]*c[0])+a[2]*(b[0]*c[1]-b[1]*c[0])
for v in vec:
    perp=[u for u in vec if bil(u,v)==0]
    found=any(bil(a,b)==0 and det(v,a,b)!=0 for a in perp for b in perp)
    assert found==(v[0]**2!=v[1]**2 or (v[0]==v[1]==0)),v
print("all checks passed: inertia, null dimension n-(r+|s|)/2 (attained and not exceeded), criterion for",len(vec),"integer vectors")
