"""Test the h-transform on a random absorbing chain by path enumeration, and the walk formula i(2r-i)/3."""
import numpy as np, itertools, sympy as sp
rng=np.random.default_rng(3); r=4
P=np.zeros((r+1,r+1)); P[0,0]=P[r,r]=1
for i in range(1,r): P[i]=rng.dirichlet(np.ones(r+1))
lim=np.linalg.matrix_power(P,4000); h=lim[:,0]      # P_i(A) from the limit, not from the formula
lam=rng.dirichlet(np.ones(r+1)); PA=lam@h
Pt=np.array([[P[i,j]*h[j]/h[i] for j in range(r)] for i in range(r)]); assert np.allclose(Pt.sum(1),1)
# joint law of (X_0..X_3, X_4003=0) against lambda~ P~ P~ P~
err=0
for w in itertools.product(range(r+1),repeat=4):
    joint=lam[w[0]]*P[w[0],w[1]]*P[w[1],w[2]]*P[w[2],w[3]]*lim[w[3],0]/PA
    claim=0 if r in w else lam[w[0]]*h[w[0]]/PA*Pt[w[0],w[1]]*Pt[w[1],w[2]]*Pt[w[2],w[3]]
    err=max(err,abs(joint-claim))
print("path law error",err); assert err<1e-12
for r in range(2,10):
    # E[T;A] by direct summation of the killed walk
    Q=np.zeros((r-1,r-1))
    for a in range(r-2): Q[a,a+1]=Q[a+1,a]=.5
    I=np.eye(r-1); N=np.linalg.inv(I-Q); e=np.zeros(r-1); e[0]=.5
    pA=N@e; ET=N@N@e                         # sum Q^{n-1}e, sum n Q^{n-1}e
    for i in range(1,r):
        assert abs(pA[i-1]-(r-i)/r)<1e-10
        assert abs(ET[i-1]/pA[i-1]-i*(2*r-i)/3)<1e-9
print("E[T|A]=i(2r-i)/3 for r=2..9: PASS")
