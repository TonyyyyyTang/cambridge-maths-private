"""Exact linear solve on a truncated chain built from the joint moves, and a simulation."""
import numpy as np
from scipy.sparse import lil_matrix; from scipy.sparse.linalg import spsolve
def times(q,r,N=1500,target=0):
    # D = Z-Y, states D=2,4,..; build from independent student (+-1) and porter steps
    A=lil_matrix((N,N)); b=np.ones(N)
    for i in range(N):
        X=i+1; l=r if X==1 else q; A[i,i]+=1
        for s in (1,-1):
            for p,pr in ((-1,l),(1,1-l)):
                Y=X+(p-s)//2; Y=min(Y,N)
                if Y>target: A[i,Y-1]-=pr/2
        if X<=target: A[i,:]=0;A[i,i]=1;b[i]=0
    return spsolve(A.tocsr(),b)
for q,r in [(.75,.3),(.6,.9),(.9,.05)]:
    e=2/(2*q-1); v=times(q,r)
    for m in (1,2,5): print(q,r,m,v[m-1],2/r+(m+1/r-2)*e); assert abs(v[m-1]-(2/r+(m+1/r-2)*e))<1e-6
    for m in (2,3,6): assert abs(times(q,r,target=m-1)[m-1]-e)<1e-6
rng=np.random.default_rng(1);q,r,m=.75,.4,3;n=100000
Y=np.zeros(n,int);Z=Y+2*m;T=np.zeros(n);a=np.ones(n,bool)
while a.any():
    T[a]+=1;L=np.where(Z-Y==2,r,q);Zs=np.where(rng.random(n)<L,-1,1);Ys=rng.choice([-1,1],n)
    Z=Z+Zs*a;Y=Y+Ys*a;a=Z!=Y
print("simulation",T.mean(),"+-",T.std()/n**.5,"formula",2/r+(m+1/r-2)*2/(2*q-1)); assert abs(T.mean()-(2/r+(m+1/r-2)*4))<5*T.std()/n**.5
