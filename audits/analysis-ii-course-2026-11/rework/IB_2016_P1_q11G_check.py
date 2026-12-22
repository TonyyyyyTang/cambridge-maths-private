from fractions import Fraction as Fr
import random, sympy as sp
random.seed(3)
lam=sp.Rational(1,5)
assert (1+lam)*lam/(1-lam)==sp.Rational(3,10)<sp.Rational(1,3)
def norm(u): return abs(u[0])+abs(u[1])           # l1 metric on Q^2, exact
def dist(u,v): return norm((u[0]-v[0],u[1]-v[1]))
def run(x):                                        # x_n -> 0, a removed point; d_m = |x_m|
    N=len(x); dm=[norm(p) for p in x]
    assert all(v>0 for v in dm)
    for m in range(0,N,3):
        for n in range(0,N,3):
            assert dm[m]-dm[n]<=dist(x[m],x[n])<=dm[m]+dm[n]
    idx=[0]
    for j in range(1,N):
        if dm[j]<=dm[idx[-1]]/5: idx.append(j)
    y=[x[i] for i in idx]; K=len(y); assert K>=4 and len(set(y))==K
    for m in range(1,K-1): assert dist(y[m+1],y[m])<=Fr(1,3)*dist(y[m],y[m-1])
    for m in range(K-1):
        for n in range(K-1): assert dist(y[m+1],y[n+1])<=Fr(1,2)*dist(y[m],y[n])
    return K
Ks=[run([(Fr(1,n),Fr(0)) for n in range(1,400)])]
for _ in range(30):
    x=[]
    for n in range(1,150):
        r=Fr(random.randint(1,40),10)*Fr(1,n*n)
        u=Fr(random.randint(-10,10),10)
        x.append((r*u,r*(1-abs(u))*random.choice([-1,1])))
    Ks.append(run(x))
print("PASS constant 3/10; (iv) and both inequalities of (v) exact on",len(Ks),"Cauchy sequences")
