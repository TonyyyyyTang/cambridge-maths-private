import random
from fractions import Fraction as Q
from math import sqrt
random.seed(1)
step=lambda s,up:(s[1],s[0]+s[1] if up else abs(s[0]-s[1]))
# (i) exact absorption bracket for 3 before 0 by enumerating the law
law={(1,1):Q(1)};hit=Q(0)
for _ in range(80):
    new={}
    for s,p in law.items():
        for up in (0,1):
            t=step(s,up)
            if t[1]==3: hit+=p/2
            elif t[1]!=0: new[t]=new.get(t,0)+p/2
    law=new
print("P(3 before 0)",float(hit),3/7,"left",float(sum(law.values()))); assert abs(hit+0-Q(3,7))<1e-12
# (ii) P_(1,2)(hit (1,1) within n steps): exact law of the pair chain for n=17, compared with
# the height walk (+2/-1 from 2, absorbed at 0); the walk is then run to n=3000 for the limit
def pairs_hit(start,target,n):
    law={start:1.0};h=0
    for _ in range(n):
        new={}
        for s,p in law.items():
            for up in (0,1):
                t=step(s,up)
                if t==target:h+=p/2
                else:new[t]=new.get(t,0)+p/2
        law=new
    return h
def walk_hit(n):
    law={2:1.0};h=0
    for _ in range(n):
        new={}
        for s,p in law.items():
            if p<1e-18: continue
            for d in(2,-1):
                if s+d==0:h+=p/2
                else:new[s+d]=new.get(s+d,0)+p/2
        law=new
    return h
a,b,c=pairs_hit((1,2),(1,1),17),pairs_hit((3,5),(2,3),17),walk_hit(17)
print("hit within 17 steps: (1,2)->(1,1)",a,"(3,5)->(2,3)",b,"walk",c); assert abs(a-c)<1e-12 and abs(b-c)<1e-12
v=walk_hit(3000); print("limit",v,"(3-sqrt5)/2 =",(3-sqrt(5))/2); assert abs(v-(3-sqrt(5))/2)<1e-9
# (iii) return only at height zero: compare chain with height walk, all words of length 16
for m in range(1<<16):
    s=(1,2);h=2
    for i in range(16):
        up=m>>i&1; s=step(s,up); h+=2 if up else -1
        assert (s==(1,1))==(h==0) and min(s)>=1
        if h==0:break
# (iv) cancellation D D U = id
for a in range(9):
    for b in range(9): assert step(step(step((a,b),1),0),0)==(a,b)
# (v) growth in simulation
mins=[]
for _ in range(300):
    s=(0,1);lo=[]
    for i in range(3000):
        s=step(s,random.random()<.5)
        if i>2500:lo.append(s[1])
    mins.append(min(lo))
print("smallest F_n, 2500<n<=3000, over 300 runs has",len(str(min(mins))),"digits"); assert min(mins)>10**6
print("OK")
