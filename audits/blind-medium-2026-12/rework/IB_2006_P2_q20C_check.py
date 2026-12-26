from fractions import Fraction as F
import numpy as np
# Solve hitting/exit problems on [-N,N] with absorbing ends directly from the transition probabilities.
N=60; S=2*N+1; ix=lambda n:n+N
def pr(n):
    if n==0: return .5,.5
    return (1/3,2/3) if n>0 else (3/4,1/4)   # (down, up)
def solve(absorb):
    A=np.eye(S); b=np.zeros(S)
    for n in range(-N,N+1):
        if n in absorb: b[ix(n)]=absorb[n]; continue
        d,u=pr(n); A[ix(n),ix(n-1)]-=d; A[ix(n),ix(n+1)]-=u
    return np.linalg.solve(A,b)
h=solve({0:1,N:0,-N:0}); up=solve({N:1,-N:0})
print("P_1(hit 0)",h[ix(1)]," P_-1(hit 0)",h[ix(-1)]," P_0(+N before -N)",up[ix(0)],"3/7=",3/7)
assert abs(h[ix(1)]-.5)<1e-10 and abs(h[ix(-1)]-1/3)<1e-10 and abs(up[ix(0)]-3/7)<1e-10
rng=np.random.default_rng(1); m=40000; X=np.zeros(m,int)
for _ in range(400):
    p=np.where(X==0,.5,np.where(X>0,2/3,1/4)); X+=np.where(rng.random(m)<p,1,-1)
print("simulation P(X_400>0)",(X>0).mean(),"min|X|",abs(X).min())
assert abs((X>0).mean()-3/7)<.01
print("PASS")
