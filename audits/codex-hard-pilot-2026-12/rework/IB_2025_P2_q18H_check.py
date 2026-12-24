import numpy as np, random
from fractions import Fraction as Fr
random.seed(3); rng=np.random.default_rng(3)
def mat(q):
    N=len(q); P=np.zeros((N,N)); P[0]=q
    for i in range(1,N): P[i,i-1]=1
    return P
# (a) recursion versus formula
for _ in range(200):
    N=random.randint(1,6); T=[random.randint(1,N) for _ in range(40)]
    X=[0]
    for tk in T: X+=list(range(tk-1,-1,-1))
    S=[0]
    for tk in T: S.append(S[-1]+tk)
    for n in range(1,S[-1]+1): assert X[n]==max(S[k+1] for k in range(40) if S[k]<n)-n
print("(a) ok")
# (b) simulated transition frequencies
q=[.2,0,.5,.3]; T=rng.choice(4,p=q,size=200000)+1
X=np.concatenate([np.arange(tk-1,-1,-1) for tk in T]); C=np.zeros((4,4)); np.add.at(C,(X[:-1],X[1:]),1)
assert abs(C/C.sum(1,keepdims=True)-mat(q)).max()<5e-3
print("(b) ok")
# (c),(e): uniqueness (nullity 1), formula, limit; includes q_N=0 and periodic cases
qs=[[1.],[0,1.],[1.,0,0],[0,.5,0,.5,0],[.2,0,.5,.3],[0,0,0,1.]]+[list(rng.dirichlet(np.ones(k))) for k in range(2,7)]
for q in qs:
    N=len(q); q=np.array(q); P=mat(q); mu=(np.arange(1,N+1)*q).sum()
    pi=np.array([q[i:].sum() for i in range(N)])/mu
    assert abs(pi@P-pi).max()<1e-12 and abs(pi.sum()-1)<1e-12
    assert np.linalg.matrix_rank(np.eye(N)-P.T,tol=1e-9)==N-1
    for e in (.1,.5,.9):
        R=np.linalg.matrix_power((1-e)*P+e*np.eye(N),4096)
        assert abs(R[0]-pi).max()<1e-9 and abs(R[0,0]-1/mu)<1e-9
P=mat([0,1.]); print("(d) P(X_n=0):",[int(np.linalg.matrix_power(P,n)[0,0]) for n in range(6)])
print("(c),(e) ok")
