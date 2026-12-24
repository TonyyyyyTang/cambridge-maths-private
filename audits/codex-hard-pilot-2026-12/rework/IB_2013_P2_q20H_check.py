import numpy as np
from math import comb, lgamma, exp, log
# (i) transient biased walk on Z: f_00 = 1-|p-q|; sum P(X_n=0) should be 1/(1-f)
for p in (.6,.7,.9):
    q=1-p; s=sum(exp(lgamma(2*n+1)-2*lgamma(n+1)+n*log(p*q)) for n in range(4000))
    f=2*min(p,q)      # first-step: p*min(1,q/p)+q*min(1,p/q)
    assert abs(s-1/(1-f))<1e-8
# (i) f_ii>=f_ij f_ji on random killed (substochastic) chains = irreducible chain with leak
rng=np.random.default_rng(0)
for _ in range(200):
    P=rng.random((5,5)); P/=P.sum(1,keepdims=True)*rng.uniform(1.01,2)
    def h(j):   # prob of ever hitting j at time>=1
        keep=[k for k in range(5) if k!=j]; g=np.zeros(5)
        g[keep]=np.linalg.solve(np.eye(4)-P[np.ix_(keep,keep)],P[keep,j]); g[j]=P[j,j]+P[j,keep]@g[keep]; return g
    F=np.array([h(j) for j in range(5)]).T
    G=np.linalg.inv(np.eye(5)-P)
    for i in range(5):
        assert abs(G[i,i]-1/(1-F[i,i]))<1e-9
        for j in range(5): assert F[i,i]>=F[i,j]*F[j,i]-1e-12
print("(i) ok")
# (ii) DP of the planar walk against (2^-2n C(2n,n))^2 ; shifted start; TV between starts of equal parity
L=140; 
def start(x,y): a=np.zeros((2*L+1,2*L+1)); a[L+x,L+y]=1; return a
def step(a): return .25*(np.roll(a,1,0)+np.roll(a,-1,0)+np.roll(a,1,1)+np.roll(a,-1,1))
a=start(0,0); b=start(6,0); d=start(4,2); tv=[]
for m in range(1,121):
    a,b,d=step(a),step(b),step(d)
    if m%2==0:
        n=m//2
        assert abs(a[L,L]-(comb(2*n,n)/4**n)**2)<1e-13 and a[L,L]>=1/(4*n)-1e-13  # equality at n=1
        c=lambda k: comb(2*n,n+k)/4**n if abs(k)<=n else 0
        assert abs(b[L,L]-c(3)*c(3))<1e-13 and abs(d[L,L]-c(3)*c(1))<1e-13
        tv.append(.5*abs(a-b).sum())
assert all(x>=y-1e-12 for x,y in zip(tv,tv[1:]))
print("(ii) ok; TV(0,(6,0)) at n=2,40,120:",tv[0],tv[19],tv[-1])
# (iii) active monster: capture prob = E(#meetings from start)/E(#meetings from 0)
lp=lambda n,k: lgamma(2*n+1)-lgamma(n+k+1)-lgamma(n-k+1)-2*n*log(2)
Mx=400000
E=sum(exp(4*lp(n,50)) for n in range(50,Mx)); G=1+sum(exp(4*lp(n,0)) for n in range(1,Mx))
print("(iii) active: E meetings",E,"G0",G,"capture prob",E/G,"bound 1/49 =",1/49, "tail<",1/Mx)
assert E/G<=E<1/49
