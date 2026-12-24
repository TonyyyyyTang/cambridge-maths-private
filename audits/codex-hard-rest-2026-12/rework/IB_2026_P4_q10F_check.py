from fractions import Fraction as F
from itertools import product
import math
K=9
pts=[]
for d in product((0,1),repeat=K):           # finite ternary words, tails 000.. and 222..
    s=sum(F(2*b,3**(i+1)) for i,b in enumerate(d)); pts+=[(s,d,0),(s+F(1,3**K),d,1)]
# 1. two points of C closer than 3^-n share first n ternary digits (gap estimate)
pts.sort()
for (x,dx,_),(y,dy,_) in zip(pts,pts[1:]):
    k=next((i for i in range(K) if dx[i]!=dy[i]),None)
    assert k is None or y-x>=F(1,3**(k+1))
print("gap estimate |x-y|>=3^-k at first differing digit: ok on",len(pts),"points")
# 2. literal base-2 reading: hinted g is discontinuous at 1/4 in C
def g(x):
    while x<1: x*=2
    return int(2*x)%2 if x<2 else None      # digit after the leading 1 (terminating expansion)
def inC(x,n=400):                           # exact test by the shift map on rationals
    for _ in range(n):
        x*=3
        if x>=2: x-=2
        elif x>1: return False
    return True
q=F(1,4); assert inC(q)
below=[sum(F(2,9**j) for j in range(1,m+1)) for m in range(2,12)]
above=[b+F(2,3**(2*m+1)) for m,b in zip(range(2,12),below)]
assert all(inC(x) and x<q for x in below) and all(inC(x) and x>q for x in above)
print("g(1/4)=",g(q)," g just below:",{g(x) for x in below}," just above:",{g(x) for x in above}, float(q-below[-1]),float(above[-1]-q))
# 3. replacement h(x)= parity of position of first nonzero ternary digit
def h(x):
    k=0
    while x<F(2,3): x*=3;k+=1
    assert x<=1 
    return k%2
nz=[x for x,_,_ in pts if x>0]
for x in nz:                                # locally constant with delta=x/4
    for y in nz:
        if abs(x-y)<x/4: assert h(x)==h(y)
        
for N in range(1,60):
    k=1
    while 3**k<=2**(N+1): k+=1
    x,y=F(1,3**k),F(1,3**(k+1))
    assert int(x*2**N)==int(y*2**N)==0 and h(x)!=h(y) and inC(x) and inC(y)
print("h locally constant; for each N<60 two points share first N binary digits (all 0) with h different: ok")
