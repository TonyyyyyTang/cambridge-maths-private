from fractions import Fraction as Fr
import sympy as sp
def ret(a,r,N):
    """mean return times by first-step analysis (linear hitting equations), exact, states 0..N"""
    P=sp.zeros(N+1)
    for j,v in enumerate(a): P[0,j]=v
    for i in range(1,N+1): P[i,i]=r;P[i,i-1]=1-r
    out=[]
    for i in range(N+1):
        o=[k for k in range(N+1) if k!=i]
        h=(sp.eye(N)-P.extract(o,o)).LUsolve(sp.ones(N,1)) if N else sp.Matrix([])
        out.append(1+sum(P[i,k]*h[c] for c,k in enumerate(o)))
    return out
R=sp.Rational
for a,r in [([R(1,5),0,R(3,10),R(1,2)],R(1,3)),([0,R(1,4),R(1,4),0,R(1,2)],R(2,5)),([0,1],R(1,7)),([R(9,10),R(1,10)],R(3,4))]:
    J=len(a)-1; mu=sum(j*v for j,v in enumerate(a))
    f=[1+mu/(1-r)]+[(1-r+mu)/sum(a[i:]) for i in range(1,J+1)]
    m=ret(a,r,J); print(a,r,m); assert all(sp.simplify(u-v)==0 for u,v in zip(m,f))
# J infinite, geometric a_j=2^-(j+1), mu=1: truncate at 25
import numpy as np
r=.3;N=40;P=np.zeros((N+1,N+1));P[0]=[2.**-(j+1) for j in range(N+1)];P[0,N]+=1-P[0].sum()
for i in range(1,N+1):P[i,i]=r;P[i,i-1]=1-r
A=np.vstack([P.T-np.eye(N+1),np.ones(N+1)]);pi=np.linalg.lstsq(A,np.r_[np.zeros(N+1),1],rcond=None)[0]
print([1/pi[i] for i in range(4)],[1+1/(1-r)]+[(1-r+1)/2.**-i for i in (1,2,3)])
assert all(abs(1/pi[i]-((1+1/(1-r)) if i==0 else (2-r)*2**i))<1e-6 for i in range(6))
# transient states i>J: exact return probability = r (J=1, states 0..4)
r=R(2,7);a=[R(1,3),R(2,3)];P=sp.zeros(5)
for j,v in enumerate(a):P[0,j]=v
for i in range(1,5):P[i,i]=r;P[i,i-1]=1-r
for i in (2,3,4):
    # P(hit i from k), minimal solution: iterate from 0
    h=[Fr(0)]*5
    for _ in range(200):
        h=[Fr(1) if k==i else sum(Fr(int(P[k,l].p),int(P[k,l].q))*h[l] for l in range(5)) for k in range(5)]
    f=sum(Fr(int(P[i,l].p),int(P[i,l].q))*(1 if l==i else h[l]) for l in range(5))
    print("f_ii, i=%d:"%i,f); assert f==Fr(2,7)
