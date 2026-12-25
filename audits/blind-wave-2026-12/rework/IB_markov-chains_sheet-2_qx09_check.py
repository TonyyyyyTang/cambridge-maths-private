import random, numpy as np
from collections import Counter
random.seed(1)
# 1. simulate actual A,B,C leftovers under the policy, random ties; check hint form and transitions
c=[0,0,0]; m=0; tr={}; after=[]
STEPS=4000000
for _ in range(STEPS):
    k=sum(c); r=[random.random() for _ in c]; order=sorted((0,1,2),key=lambda i:(c[i],r[i]))
    assert c[order[0]]==0 and c[order[2]]-c[order[1]] in (0,1)
    c[order[random.random()<.5]]+=1
    if min(c)>0: c=[x-1 for x in c]; m+=1; after.append(sum(c))
    tr.setdefault(k,Counter())[sum(c)]+=1
for k in range(5):
    t=sum(tr[k].values()); print(k,{a:round(b/t,3) for a,b in sorted(tr[k].items())})
    assert set(tr[k])==({k+1} if k<2 else {k+1,k-2})
phi=(1+5**.5)/2
b=np.array(after[:len(after)//100*100]).reshape(100,-1).mean(1); se=b.std()/10; print('batch-means s.e.',se)
print('simulated mean leftovers at completions',np.mean(after),'phi',phi); assert abs(np.mean(after)-phi)<4*se
# 2. exact embedded law E Y_N from Y_0=0, using box-chain (not the recursion): absorb at a completion
K=300; Q=np.zeros((K,K)); 
for k in range(K):
    # from k: go up until a down jump, box by box
    j=k; p=1.
    while j<K-1 and p>1e-18:
        if j>=2: Q[k,j-2]+=p/2; p/=2
        j+=1
v=np.zeros(K); v[0]=1; E=[]
for N in range(1,401):
    v=v@Q; E.append(v@np.arange(K))
print('E Y_N, N=1,2,5,20,100,400:',[round(E[i-1],10) for i in (1,2,5,20,100,400)])
assert abs(E[-1]-phi)<1e-8 and all(np.diff(E)>-1e-12)
lam=1/phi; assert np.allclose(v[:40],(1-lam)*lam**np.arange(40),atol=1e-9)
# 3. invariant distribution of box chain
P=np.zeros((K,K)); P[0,1]=P[1,2]=1
for k in range(2,K):
    P[k,min(k+1,K-1)]+=.5; P[k,k-2]+=.5
pi=np.array([lam**2/3,lam/3]+[2/3*lam**k for k in range(2,K)])
assert abs(pi.sum()-1)<1e-12 and np.allclose(pi@P,pi,atol=1e-13); print('invariant distribution ok; ALL PASSED')
