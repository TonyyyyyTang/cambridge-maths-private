from fractions import Fraction as F
import random, math
random.seed(1)
# (b) moving bump: continuous, zero at 1, eventually zero on [-r,r], sup = 1
def b(n,x): return max(F(0),1-abs(n*(1-x)-1))
for n in range(1,200):
    assert b(n,F(1))==0 and b(n,1-F(1,n))==1
for r in (F(1,2),F(9,10),F(99,100)):
    N=math.ceil(2/(1-r))
    for n in range(N,N+50):
        assert all(b(n,r*F(j,200))==0 for j in range(-200,201))
for x in (F(-1),F(0),F(3,7),F(999,1000)):
    assert all(b(n,x)==0 for n in range(math.ceil(2/(1-x)),math.ceil(2/(1-x))+50))
# (d) Takagi function: exact dyadic difference quotients at a point change by exactly +-1
d=lambda x: min(x-math.floor(x),1-(x-math.floor(x)))
def T(x,m): return sum(F(1,2**k)*d(2**k*x) for k in range(m+1))  # exact at multiples of 2^-m
pts=[F(0),F(1),F(1,3),F(1,2),F(5,7)]+[F(random.randrange(10**9),10**9) for _ in range(40)]
for x in pts:
    prev=None
    for m in range(1,30):
        u=F(math.floor(x*2**m),2**m)
        if x==1: u=1-F(1,2**m)
        v=u+F(1,2**m); assert u<=x<=v
        q=(T(v,m)-T(u,m))/(v-u)
        # difference-quotient values from the full series agree: extra terms vanish at u,v
        assert T(v,m+5)==T(v,m) and T(u,m+5)==T(u,m)
        if prev is not None: assert abs(q-prev)==1
        prev=q
# (d) averages f_n(x)=n*int_x^{x+1/n} f converge uniformly (numerics on a grid)
import numpy as np
h=2**-14; g=np.arange(0,2+h/2,h); f=sum(2.0**-k*np.abs(2.0**k*g-np.round(2.0**k*g)) for k in range(40))
C=np.concatenate([[0],np.cumsum((f[1:]+f[:-1])/2*h)]); errs=[]
for p in range(2,10):
    s=2**(14-p); i=np.arange(2**14+1); errs.append(float(np.max(np.abs((C[i+s]-C[i])*2**p-f[i]))))
print("sup|f_n-f| for n=4..512:",[round(e,4) for e in errs]); assert all(a>c for a,c in zip(errs,errs[1:])) and errs[-1]<.02
print("all checks passed")
