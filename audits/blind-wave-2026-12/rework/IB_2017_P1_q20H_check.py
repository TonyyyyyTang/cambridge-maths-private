"""Exact law of the chain built from the gifts, with E[tau] from the full distribution, and simulation."""
from fractions import Fraction as F
import random
for n in range(2,31):
    law={n:F(1)}; Et=F(0); t=0; total=F(0)
    while law:
        t+=1; new={}
        for x,p in law.items():
            for gift in range(1,x):
                y=x-gift; new[y]=new.get(y,F(0))+p/(x-1)
        q=new.pop(1,F(0)); Et+=t*q; total+=q; law=new
    assert total==1 and t==n-1
    assert Et==sum(F(1,i) for i in range(1,n))
print("PASS exact E[tau]=H_{n-1}, tau<=n-1, for n=2..30")
random.seed(1)
n=20; N=200000; s=0
for _ in range(N):
    x=n;t=0
    while x>1: x-=random.randint(1,x-1); t+=1
    s+=t
H=sum(1/i for i in range(1,n)); print("n=20 simulation",s/N,"exact",H); assert abs(s/N-H)<0.02
