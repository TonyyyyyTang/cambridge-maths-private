"""Exact mean ruin times from the first-step linear system, compared with the claims."""
from fractions import Fraction as F
from itertools import combinations
from math import comb, prod
import random
def states(N,S):
    if N==1: yield (S,); return
    for a in range(1,S-N+2):
        for r in states(N-1,S-a): yield (a,)+r
def move(n,j,N): return tuple(x-1+(N if i==j else 0) for i,x in enumerate(n))
def solve(N,S):
    # symmetric reduction to sorted states, exact Gauss-Jordan
    st=sorted({tuple(sorted(s)) for s in states(N,S)}); ix={s:i for i,s in enumerate(st)}; M=len(st)
    A=[[F(0)]*(M+1) for _ in st]
    for s,i in ix.items():
        A[i][i]+=1; A[i][M]=F(1)
        for j in range(N):
            t=move(s,j,N)
            if min(t)>0: A[i][ix[tuple(sorted(t))]]-=F(1,N)
    for c in range(M):
        p=next(r for r in range(c,M) if A[r][c]!=0); A[c],A[p]=A[p],A[c]
        q=A[c][c]; A[c]=[v/q for v in A[c]]
        for r in range(M):
            if r!=c and A[r][c]!=0:
                f=A[r][c]; A[r]=[a-f*b for a,b in zip(A[r],A[c])]
    return {s:A[ix[s]][M] for s in st}
for S in range(2,16):
    for s,k in solve(2,S).items(): assert k==s[0]*s[1]
print("N=2 formula exact for S<=15")
for S in range(3,17):
    for s,k in solve(3,S).items(): assert k==F(prod(s),S-2)
print("N=3 formula exact for S<=16")
vals={}
for N,mx in ((4,16),(5,14)):
    for S in range(N,mx+1):
        for s,k in solve(N,S).items():
            vals[s]=k
            assert k<=min(a*b for a,b in combinations(s,2))
            e3=sum(prod(c) for c in combinations(s,3))
            D=comb(N-1,2)*S-2*comb(N,3)
            assert D>0 and k<=F(e3,D)
            if s.count(1)>=2: assert k==1
print("N=4,5: bounds and k=1 for two players on one pound verified")
for s in [(1,1,1,3),(1,1,2,2),(1,2,2,2),(2,2,2,2),(2,2,2,3),(3,3,3,3),(4,4,4,4)]: print(s,vals[s])
random.seed(1); tot=0; R=40000
for _ in range(R):
    n=(3,3,3,3)
    while min(n)>0: n=move(n,random.randrange(4),4); tot+=1
print("simulation (3,3,3,3):",tot/R,"exact",float(vals[(3,3,3,3)])); assert abs(tot/R-float(vals[(3,3,3,3)]))<.08
# pair and triple drifts for general N
for N in range(3,8):
    n=[random.randint(1,30) for _ in range(N)]
    d2=sum(F(prod(move(n,j,N)[:2]),N) for j in range(N))-n[0]*n[1]
    d3=sum(F(prod(move(n,j,N)[:3]),N) for j in range(N))-prod(n[:3])
    assert d2==-1 and d3==-(sum(n[:3])-2)
print("drifts -1 (pairs), -(sum-2) (triples) OK\nALL PASS")
