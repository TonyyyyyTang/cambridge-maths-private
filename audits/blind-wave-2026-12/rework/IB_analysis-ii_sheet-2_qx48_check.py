from fractions import Fraction as F
import random
random.seed(2)
def make(phi):
    # any continuous 2-periodic f with the listed properties; phi: middle piece [0,1]->[0,1], phi(0)=0, phi(1)=1
    def f(t):
        t=t%2
        if t<=F(1,3): return F(0)
        if t<F(2,3): return phi(3*t-1)
        if t<=1: return F(1)
        return phi(2-t)  # descends from 1 at t=1 to 0 at t=2
    return f
N=40
for phi in (lambda s:s, lambda s:s*s, lambda s:s*s*(3-2*s)):
    f=make(phi)
    for trial in range(60):
        kind=trial%4
        if kind==0: a=[1]*N; b=[0]*N
        elif kind==1: a=[1]*N; b=[1]*N
        else: a=[random.randint(0,1) for _ in range(N)]; b=[random.randint(0,1) for _ in range(N)]
        c=[v for p in zip(a,b) for v in p]
        t=sum(F(2*ck,3**(k+2)) for k,ck in enumerate(c))      # k+1 is the index
        assert 0<=t<=F(1,3)
        X=[f(3**(2*n-1)*t) for n in range(1,N+1)]; Y=[f(3**(2*n)*t) for n in range(1,N+1)]
        assert X==a and Y==b
        assert all(f(3**m*t)==0 for m in range(2*N+1,2*N+8))   # finite string: later terms vanish
# infinite string: point (1,1) is t=1/3 , all f(3^m t)=1 (3^m t is odd integer)
f=make(lambda s:s); assert all(f(3**m*F(1,3))==1 for m in range(1,60))
# point (1,0): t=sum_{k odd}2*3^{-k-1}=1/4 ; (0,1): t=1/12
assert all(f(3**m*F(1,4))==(m%2) for m in range(1,60)); assert all(f(3**m*F(1,12))==1-(m%2) for m in range(1,60))
print("digit recovery f(3^m t)=c_m exact; corners t=1/3,1/4,1/12,0 OK")
