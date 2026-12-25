"""Runs the nested-ball construction exactly for U_n = R minus {q_n}, q_n listing rationals of [0,1],
and tests the empty-intersection example."""
from fractions import Fraction as F
qs=[]
for d in range(1,40):
    for p in range(d+1):
        q=F(p,d)
        if q not in qs: qs.append(q)
# construction: closed balls [x-r,x+r] inside U_n and inside the previous open ball
x,r=F(0),F(1)          # start from the open ball (-1,1)
balls=[]
for n,q in enumerate(qs,1):
    y = x if x!=q else x+r/2             # a point of U_n in B(x,r)
    s=min(F(1,n),abs(y-q)/2,(r-abs(y-x))/2)
    assert s>0
    assert not (y-s<=q<=y+s)             # A_n inside U_n
    assert x-r<y-s and y+s<x+r           # A_n inside B(x_{n-1},r_{n-1})
    assert 2*s<=F(2,n)                   # diam A_n <= 2/n
    balls.append((y-s,y+s)); x,r=y,s
lo,hi=balls[-1]
assert all(a<=lo and hi<=b for a,b in balls)
assert all(not(lo<=q<=hi) for q in qs)
# A_n=[n,oo): every real t is excluded by some A_n
import math
assert all(t<math.floor(t)+1 for t in (-3.2,0,7,1e6+.5))
print("PASS: nested balls for",len(qs),"dense open sets; final ball avoids every removed point")
