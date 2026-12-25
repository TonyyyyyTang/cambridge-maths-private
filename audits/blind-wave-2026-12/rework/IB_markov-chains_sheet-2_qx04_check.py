import itertools, random
from fractions import Fraction as F
# 1. exact Markov property and transition law by enumeration of Y's
f={1:F(1,6),3:F(1,3),4:F(1,2)}; T=5
joint={}
for ys in itertools.product(f,repeat=T+1):
    p=F(1)
    for y in ys: p*=f[y]
    S=[0]
    for y in ys: S.append(S[-1]+y)
    X=tuple(min(s for s in S if s>=n)-n for n in range(T+1))
    joint[X]=joint.get(X,0)+p
def tr(i,j): return F(int(j==i-1)) if i>0 else f.get(j+1,F(0))
for X,p in joint.items():
    q=F(int(X[0]==0))
    for a,b in zip(X,X[1:]): q*=tr(a,b)
    assert p==q
assert sum(joint.values())==1
print('path law equals chain law on',len(joint),'paths')
# 2. renewal sequence u_n -> 1/mu, several gcd-1 laws
def u(f,n):
    u=[1.0]
    for k in range(1,n+1): u.append(sum(p*u[k-m] for m,p in f.items() if m<=k))
    return u
for g in ({1:1/6,3:1/3,4:1/2},{6:.5,10:.3,15:.2},{2:.9,3:.1}):
    mu=sum(m*p for m,p in g.items()); U=u(g,3000); print('u_3000=%.8f 1/mu=%.8f'%(U[-1],1/mu)); assert abs(U[-1]-1/mu)<1e-8
# 3. infinite mean: P(Y>k)=(k+1)^(-1/2)
import numpy as np
N=8000; k=np.arange(N+1); tail=(k+1.)**-.5; ff=np.zeros(N+1); ff[1:]=tail[:-1]-tail[1:]
U=np.zeros(N+1);U[0]=1
for n in range(1,N+1): U[n]=ff[1:n+1]@U[n-1::-1][:n]
print('mu=inf: u_n at 100,1000,8000:',U[[100,1000,8000]]); assert U[8000]<U[1000]<U[100]<.06
assert abs(U@tail[::-1]-1)<1e-9   # last-renewal identity
print('all checks passed')
