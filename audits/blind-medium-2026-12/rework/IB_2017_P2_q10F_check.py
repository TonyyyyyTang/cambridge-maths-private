import numpy as np, sympy as sp
from sympy.utilities.iterables import partitions
rng=np.random.default_rng(0); rk=lambda M: np.linalg.matrix_rank(M) if M.size else 0
def rm(a,b,r): return (rng.integers(-3,4,(a,r))@rng.integers(-3,4,(r,b))).astype(float)
hit=set()
for _ in range(3000):
    u,v,w=rng.integers(1,6,3); A=rm(v,u,rng.integers(1,min(u,v)+1)); B=rm(w,v,rng.integers(1,min(v,w)+1))
    r,a,b=rk(B@A),rk(A),rk(B); assert a+b-v<=r<=min(a,b); hit.add((r==min(a,b),r==a+b-v))
print("inequalities hold; (upper equality, lower equality) seen:",sorted(hit))
E1=np.diag([1,0]);E2=np.diag([0,1])
print("E1E1: r=",rk(E1@E1)," bounds",2*1-2,1,"; E2E1: r=",rk(E2@E1)," bounds",0,1)
for n in range(1,9):
    # nilpotent Jordan types of size 2n with exactly 2 blocks (nullity 2), all blocks <= n
    T=[p.copy() for p in partitions(2*n,m=2,k=n) if sum(p.values())==2]; assert T==[{n:2}]
    J=np.zeros((2*n,2*n)); 
    for i in range(2*n-1):
        if i!=n-1: J[i,i+1]=1
    P=np.linalg.matrix_power
    assert rk(J)==2*n-2 and not P(J,n).any() and [rk(P(J,k)) for k in range(1,n)]==[2*n-2*k for k in range(1,n)]
print("only Jordan type is (n,n), and rank alpha^k = 2n-2k, n<=8: ok")
