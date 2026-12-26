"""Shrinking lemma on all topologies on 4 points; distance function and the curves F1, F2 in the plane (closures of W1, W2 are handled by proof)."""
import itertools, numpy as np
n=4; full=2**n-1; count=norm=0
for bits in range(2**(full-1)):
    O={0,full}|{i+1 for i in range(full-1) if bits>>i&1}
    if any(u|v not in O or u&v not in O for u in O for v in O): continue
    count+=1; C={full^u for u in O}
    cl=lambda s:min((c for c in C if s&~c==0),key=lambda c:bin(c).count('1'))
    pairs=[(p,q) for p in C for q in C if p&q==0]
    sep=lambda p,q,test:any(p&~u==0 and q&~v==0 and test(u,v) for u in O for v in O)
    if all(sep(p,q,lambda u,v:u&v==0) for p,q in pairs):
        norm+=1; assert all(sep(p,q,lambda u,v:cl(u)&cl(v)==0) for p,q in pairs)
print("topologies on 4 points",count,"normal",norm,": all normal ones satisfy the closure version"); assert count==355
rng=np.random.default_rng(0)
s=np.exp(np.linspace(-9,9,20001)); F1=np.c_[-s,1/s]; F2=np.c_[s,1/s]
assert (F1[:,0]*F1[:,1]< -.5).all() and (F2[:,0]*F2[:,1]>.5).all()
gap=min(np.hypot(*(F2-p).T).min() for p in F1[:200]); print("smallest sampled distance between F1 and F2:",gap,"(no uniform gap)"); assert gap<1e-3
P=rng.uniform(-6,6,(300,2)); Q=P+rng.normal(size=P.shape)*.3
d=lambda A,F:np.array([np.hypot(*(F-a).T).min() for a in A])
assert (abs(d(P,F1)-d(Q,F1))<=np.hypot(*(P-Q).T)+1e-12).all(); print("1-Lipschitz ok")
print("ALL OK")
