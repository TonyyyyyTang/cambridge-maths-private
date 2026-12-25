from fractions import Fraction as F
import random, math
random.seed(2)
def phi(x):
    r=x%2; return r if r<=1 else 2-r
for _ in range(20000):
    s,t=[F(random.randint(-999,999),random.randint(1,99)) for _ in 'st']; assert abs(phi(s)-phi(t))<=abs(s-t)
worst=None
def strictly_between(a,b):
    lo,hi=min(a,b),max(a,b); return math.floor(lo)+1<hi
for _ in range(1500):
    x=random.choice([F(random.randint(-500,500),random.randint(1,97)),F(random.randint(-50,50),4**random.randint(0,4)),F(random.randint(-50,50),2*4**random.randint(0,4))])
    for m in range(1,9):
        d=F(1,2*4**m); ok=[e for e in (d,-d) if not strictly_between(4**m*x,4**m*(x+e))]
        assert ok
        for e in ok:
            # terms n>m vanish: verify some
            assert all(phi(4**n*(x+e))==phi(4**n*x) for n in range(m+1,m+5))
            q=sum(F(3,4)**n*(phi(4**n*(x+e))-phi(4**n*x)) for n in range(m+1))/e
            r=abs(q)/F(3**m+1,2); assert r>=1; worst=r if worst is None else min(worst,r)
print('min of |quotient|/((3^m+1)/2) =',worst,'; ALL PASSED')
