from itertools import product
from fractions import Fraction as F
def run(n,p):
    th=p[0]*p[1]*p[2]; e=e2=eh=F(0); cond={}
    for x in product(range(3),repeat=n):
        w=F(1)
        for t in x: w*=p[t]
        c=tuple(x.count(i) for i in range(3)); hat=int(x[:3]==(0,1,2))
        s=F(c[0]*c[1]*c[2],n*(n-1)*(n-2)); e+=w*s; e2+=w*s*s; eh+=w*hat
        a=cond.setdefault(c,[0,0]); a[0]+=hat; a[1]+=1
    assert e==th==eh
    for c,(a,b) in cond.items(): assert F(a,b)==F(c[0]*c[1]*c[2],n*(n-1)*(n-2))<=F(1,6)
    v=e2-th*th
    q=p[0]*p[1]+p[1]*p[2]+p[2]*p[0]
    f=th*(1+(n-3)+(n-3)*(n-4)*q+(n-3)*(n-4)*(n-5)*th)/(n*(n-1)*(n-2))-th*th
    assert v==f
    return th,v
for n in range(3,9):
    for p in [(F(1,3),)*3,(F(1,2),F(1,3),F(1,6)),(F(9,10),F(1,20),F(1,20))]:
        th,v=run(n,p); assert v<=th/6-th*th<th*(1-th); print(n,[str(t) for t in p],"var*",float(v),"< theta(1-theta)",float(th*(1-th)))
th,v=run(4,(F(1,2),F(1,2),F(0))); print("degenerate theta=0: var* =",v,", theta(1-theta)=",th*(1-th))
