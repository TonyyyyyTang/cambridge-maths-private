"""Exact-arithmetic tests of the inequalities in (b), (c), (d)."""
from fractions import Fraction as Q
from math import gcd
import random
random.seed(1)
# (c): random finite open covers of [c,d]: length of cover must exceed d-c
n=0
while n<3000:
    I=[(lambda u,w:(u,u+w))(Q(random.randint(-10,100),10),Q(random.randint(1,60),10)) for _ in range(random.randint(1,8))]
    c=Q(random.randint(0,50),10); d=c+Q(random.randint(1,50),10)
    x=c; ok=True                       # sweep: x is the leftmost point not yet known covered
    while x<=d:
        r=[v for u,v in I if u<x<v]
        if not r: ok=False;break
        x=max(r)
    if ok:
        n+=1; assert d-c < sum(v-u for u,v in I)
print("(c) 3000 random finite covers: OK")
# (d),(b): f(p/q)=1/q for q<=Qm, 0 otherwise, on [0,1]; D_f = finite set S
for Qm in (3,5,8):
    S={Q(p,q):Q(1,q) for q in range(1,Qm+1) for p in range(q+1) if gcd(p,q)==1}
    M=max(S.values())
    for eps in (Q(1,2),Q(1,10),Q(1,50)):
        w=eps/(4*len(S))               # I_j=(s-w,s+w), total eps/2 < eps
        delta=w                        # x in F => |x-s|>=w for all s => f=0 on (x-w,x+w)
        N=int(1/delta)+1; h=Q(1,N)     # mesh h<delta
        assert h<delta
        hit={}
        for s,v in S.items():
            k=s/h; f=k.numerator//k.denominator
            for kk in ([f] if k!=f else [f-1,f]):
                if 0<=kk<N: hit[kk]=max(hit.get(kk,0),v)
        UL=sum(v*h for v in hit.values())   # inf is 0 on every cell
        assert UL < 2*(1+M)*eps
        # (b): cells whose interior meets E_j have total length < j(U-L)
        for j in (1,2,3,10):
            K=[k for k in range(N) if any(k*h<s<(k+1)*h and v>Q(1,j) for s,v in S.items())]
            assert (not K) or len(K)*h < j*UL
        print("Qm",Qm,"eps",eps,"U-L=%.5f bound=%.5f"%(UL,2*(1+M)*eps))
print("ALL OK")
