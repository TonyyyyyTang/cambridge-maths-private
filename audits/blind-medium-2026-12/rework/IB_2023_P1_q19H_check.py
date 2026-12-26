"""Exact propagation on the tree and on the length chain; return probabilities; invariance."""
from fractions import Fraction as F
import numpy as np, itertools
def step(d,p0,p1):
    p=1-p0-p1; e={}
    for b,m in d.items():
        for t,w in ((b+'0',p0),(b+'1',p1),(b[:-1],p)): e[t]=e.get(t,0)+m*w
    return e
# law of the length: tree chain vs birth-death chain (exact), and aperiodicity at the root
p0,p1=F(1,5),F(1,10); q=p0+p1; p=1-q
d={'':F(1)}; L=[F(1)]+[F(0)]*14
for n in range(1,13):
    d=step(d,p0,p1); N=[F(0)]*15; N[0]=p*(L[0]+L[1])
    for k in range(1,14): N[k]=q*L[k-1]+p*L[k+1]
    L=N
    for k in range(13): assert sum(m for b,m in d.items() if len(b)==k)==L[k]
    assert d['']>0
# invariance of pi(b)=(1-rho) prod(p_bi/p) for all b up to length 6
rho=q/p
pi=lambda b:(1-rho)*(p0/p)**b.count('0')*(p1/p)**b.count('1')
for k in range(7):
    for t in itertools.product('01',repeat=k):
        b=''.join(t); inflow=p*(pi(b+'0')+pi(b+'1'))+(p*pi(b) if b=='' else (p0 if b[-1]=='0' else p1)*pi(b[:-1]))
        assert inflow==pi(b)
# long-run law of the length
def law(q,n,K):
    p=1-q; x=np.zeros(K); x[0]=1
    for _ in range(n):
        y=np.zeros(K); y[0]=p*(x[0]+x[1]); y[1:-1]=q*x[:-2]+p*x[2:]; y[-1]=q*x[-2]; x=y
    return x
for qq in (.1,.3,.45):
    r=qq/(1-qq); x=law(qq,8000,400); assert np.allclose(x[:30],(1-r)*r**np.arange(30),atol=1e-9),qq
# hitting probability of the root from length 1: min(1,p/q); mean return time 1/(1-rho)
def hit(q,n,K=6000):
    p=1-q; x=np.zeros(K); x[1]=1; h=0; m=0
    for t in range(1,n+1):
        a=p*x[1]; h+=a; m+=t*a; y=np.zeros(K); y[1:-1]=p*x[2:]; y[2:]+=q*x[1:-1]; x=y
    return h,m
h,m=hit(.3,3000,3100); assert abs(h-1)<1e-9 and abs((1-.3)*1+.3*(1+m)-1/(1-3/7))<1e-8
h,_=hit(.6,3000,3100); assert abs(h-2/3)<1e-9
h1,m1=hit(.5,1000,1100); h2,m2=hit(.5,4000,4100); assert 1-h2<.6*(1-h1) and m2>1.8*m1
print("all checks passed; critical case: 1-h",1-h1,1-h2,"truncated mean",m1,m2)
