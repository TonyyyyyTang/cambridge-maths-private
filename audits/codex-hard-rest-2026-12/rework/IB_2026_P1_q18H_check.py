import sympy as sp, numpy as np
R=sp.Rational
P=sp.Matrix([[0,R(1,2),R(1,2)],[R(2,3),0,R(1,3)],[R(2,3),R(1,3),0]])
Q=P.extract([0,2],[0,2]); h=(sp.eye(2)-Q).inv()*sp.ones(2,1); print("b(i)",h[0]); assert h[0]==R(9,4)
# b(ii): pair chain (X_{t-1},X_t), absorbed at (g,w); fresh start = bark with no predecessor
S=[(i,j) for i in range(3) for j in range(3) if P[i,j]!=0 and (i,j)!=(1,2)]+[(None,0)]
M=sp.zeros(len(S))
for a,(i,j) in enumerate(S):
    for k in range(3):
        if (j,k) in S: M[a,S.index((j,k))]+=P[j,k]
e=(sp.eye(len(S))-M).inv()*sp.ones(len(S),1); print("b(ii)",e[S.index((None,0))]); assert e[S.index((None,0))]==R(39,4)
# (c) direct solve on truncated augmented chain (X,D), D from m-1 down to m-L; no use of beta,gamma,omega
from scipy.sparse import lil_matrix,eye; from scipy.sparse.linalg import spsolve
Pn=np.array(P.tolist(),float); inc=[1,0,-1]; L=1500
A=lil_matrix((3*L,3*L))                    # index: level gap j=m-D-1 >=0
for j in range(L):
    for x in range(3):
        for y in range(3):
            jj=j-inc[y]
            if 0<=jj<L: A[3*j+x,3*jj+y]+=Pn[x,y]
T=spsolve((eye(3*L)-A.tocsr()).tocsc(),np.ones(3*L))
for m in (1,2,3,7):
    t=T[3*(m-1):3*m]; print("c m=",m,"from bark,growl,whine:",t)
    assert np.allclose(t,[10*m,10*m-19/4,10*m-29/4],atol=1e-6)
# Monte Carlo
rng=np.random.default_rng(0); cum=Pn.cumsum(1).tolist(); tot=0;N=20000
for _ in range(N):
    x=0;d=0;n=0
    while d<2:
        u=rng.random(); x=0 if u<cum[x][0] else 1 if u<cum[x][1] else 2
        d+=inc[x]; n+=1
    tot+=n
print("Monte Carlo m=2:",tot/N,"(expect 20)"); assert abs(tot/N-20)<.8
