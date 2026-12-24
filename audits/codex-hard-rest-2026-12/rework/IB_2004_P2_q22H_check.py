import numpy as np
from scipy.sparse import lil_matrix,identity,csr_matrix
from scipy.sparse.linalg import spsolve
# index: 0 ->0, n->2n-1, n'->2n
def chain(q,N):
    p=1-q; P=lil_matrix((2*N+1,2*N+1)); P[0,2]=1
    for n in range(1,N+1):
        P[2*n-1,0 if n==1 else 2*n-3]=q; P[2*n,2*n-1]=q
        if n<N: P[2*n-1,2*n+2]=p; P[2*n,2*n+2]=p
    return csr_matrix(P)     # mass leaving above level N is killed
def h0(q,N):                 # P(hit 0 before level N+1)
    P=chain(q,N)[1:,:]; Q=P[:,1:]; return spsolve((identity(2*N)-Q).tocsc(),P[:,0].toarray().ravel())
for q in (.3,.5,.6):
    p=1-q; h=h0(q,400); x=q/(p*(1+q))
    print("q",q,"P_1(hit0)",h[0],"x",x,"P_1'(hit0)",h[1],"q^2/p",q*q/p); assert abs(h[0]-x)<1e-6 and abs(h[1]-q*q/p)<1e-6
g=(5**.5-1)/2
for N in (100,1000,10000):
    e=1-h0(g,N)[1]; print("critical N",N,"escape*N",e*N)
assert e<2e-4
for q in (.63,.7,.8,.95):
    p=1-q; N=1500; r=p*(1+q)/q; D=q*q+q-1
    P=chain(q,N); pi=np.zeros(2*N+1); pi[0]=D/(q*(q+2)); n=np.arange(1,N+1)
    pi[2*n-1]=D/(q*q*(q+2))*r**(n-1.); pi[2*n]=D/(q*(q+2))*r**(n-1.)
    # mean return time from an independent hitting-time solve
    Q=P[1:,1:]; m=spsolve((identity(2*N)-Q).tocsc(),np.ones(2*N)); ret=1+m[1]
    print("q",q,"sum",pi.sum(),"max balance err",abs(P.T@pi-pi).max(),"1/mean return",1/ret,"pi_0",pi[0])
    assert abs(pi.sum()-1)<1e-9 and abs(P.T@pi-pi).max()<1e-12 and abs(1/ret-pi[0])<1e-6
