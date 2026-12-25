import numpy as np
from fractions import Fraction as Fr
rng=np.random.default_rng(1)
P=[[Fr(0),Fr(1,2),Fr(1,2),Fr(0)],[Fr(1,3),Fr(1,3),Fr(0),Fr(1,3)],[Fr(0),Fr(0),Fr(0),Fr(1)],[Fr(1,7),Fr(2,7),Fr(4,7),Fr(0)]]
def G(i,u):
    c=Fr(0)
    for j,p in enumerate(P[i]):
        c+=p
        if u<c: return j
    return 0
# exact lengths of {u:G(i,u)=j} on the common grid 1/42 (all break points are multiples)
for i in range(4):
    cnt=[Fr(0)]*4
    for k in range(42): cnt[G(i,Fr(2*k+1,84))]+=Fr(1,42)
    assert cnt==P[i]
# simulation: empirical transitions and dependence on previous state
Pf=np.array(P,float); cum=Pf.cumsum(1); N=400000; X=np.zeros(N+1,int); U=rng.random(N)
for n in range(N): X[n+1]=min(np.searchsorted(cum[X[n]],U[n],side='right'),3)
T=np.zeros((4,4,4)); np.add.at(T,(X[:-2],X[1:-1],X[2:]),1)
mx=0
for k in range(4):
    for i in range(4):
        s=T[k,i].sum()
        if s>5000: mx=max(mx,abs(T[k,i]/s-Pf[i]).max())
print('max |P(X_{n+1}=j|X_n=i,X_{n-1}=k)-p_ij| =',mx); assert mx<.02
# converse on a given chain: rebuild uniforms Y from the chain and extra uniforms V
V=rng.random(N); low=np.hstack([np.zeros((4,1)),cum[:,:-1]])
Y=low[X[:-1],X[1:]]+V*Pf[X[:-1],X[1:]]
from scipy.stats import kstest
print('KS of rebuilt Y, lag-1 corr:',kstest(Y,'uniform').statistic,np.corrcoef(Y[:-1],Y[1:])[0,1])
assert kstest(Y,'uniform').statistic<.004 and abs(np.corrcoef(Y[:-1],Y[1:])[0,1])<.008
assert all(max(abs(np.histogram(Y[X[:-1]==i],10,(0,1))[0]/(X[:-1]==i).sum()-.1))<.006 for i in range(4))
# dependence of X0 on Y1 destroys the formula: X0=1{Y1<1/2}, G(i,u)=1{u<1/2}
u=rng.random(100000); X0=(u<.5); X1=(u<.5); print('dependent X0: P(X1=1|X0=1)=',X1[X0].mean(),'but Leb=0.5'); print('PASS')
