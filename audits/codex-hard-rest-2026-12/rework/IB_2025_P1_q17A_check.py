import numpy as np
rng=np.random.default_rng(0)
def house(x,off,n):            # reflection with u=(0,x-alpha e1); genuine reflection even if x=0
    al=-np.linalg.norm(x) if x[0]>=0 else np.linalg.norm(x)
    v=x.astype(float).copy(); v[0]-=al
    if not x.any(): v[0]=1
    u=np.zeros(n);u[off:]=v
    return np.eye(n)-2*np.outer(u,u)/(u@u)
def isrefl(H):
    n=len(H); e=np.linalg.eigvalsh(H)
    return np.allclose(H,H.T) and np.allclose(H@H.T,np.eye(n)) and np.allclose(e,[-1]+[1]*(n-1))
cases=[rng.normal(size=(n,n)) for n in range(1,9)]+[np.zeros((4,4)),np.eye(5),np.diag([1.,0,2,0]),np.triu(rng.normal(size=(5,5)))]
M=rng.normal(size=(6,6));M[:,2]=0;M[:,4]=M[:,0];cases.append(M)
for A in cases:
    n=len(A);R=A.copy()
    for k in range(n):
        H=house(np.where(abs(R[k:,k])<1e-13,0,R[k:,k]),k,n); assert isrefl(H); R=H@R
    assert np.allclose(np.tril(R,-1),0)
    S=A+A.T;C=S.copy();Q=np.eye(n)
    for k in range(n-2):
        H=house(np.where(abs(C[k+1:,k])<1e-13,0,C[k+1:,k]),k+1,n);C=H@C@H;Q=H@Q
    assert np.allclose(Q@Q.T,np.eye(n)) and np.allclose(Q@S@Q.T,C) and np.allclose(C,C.T)
    assert np.allclose(np.tril(C,-2),0) and np.allclose(np.linalg.eigvalsh(C),np.linalg.eigvalsh(S))
print(len(cases),'matrices (random, zero, identity, singular, triangular): exactly n genuine reflections give R; Q S Q^T tridiagonal: OK')
