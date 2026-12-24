import sympy as sp, numpy as np
x1,x2,x3=x=sp.symbols('x1:4')
q=-3*x1**2+x2**2+2*x1*x2-2*x1*x3+2*x2*x3
assert sp.expand(q-(x1+x2+x3)**2+(2*x1+x3)**2)==0
A=sp.hessian(q,x)/2
ev=np.linalg.eigvalsh(np.array(A,float)); print("eigenvalues",ev,"rank",A.rank())
assert A.rank()==2 and (ev>1e-9).sum()==1 and (ev<-1e-9).sum()==1
# run the constructive halving proof for random complex forms, d=1..4, n=2^d
rng=np.random.default_rng(0)
def diag_basis(M):            # congruence basis P (columns) with P^T M P diagonal, entries 0/1
    n=len(M); 
    if n==0: return np.zeros((0,0),complex)
    if abs(M).max()<1e-10: return np.eye(n,dtype=complex)
    i=np.argmax(abs(np.diag(M))); v=np.eye(n,dtype=complex)[:,i]
    if abs(M[i,i])<1e-8:
        i,j=np.unravel_index(np.argmax(abs(M)),M.shape); v=np.zeros(n,complex); v[i]=v[j]=1
    v=v/np.sqrt(v@M@v+0j)
    w=(v@M)[None,:]; W=np.linalg.svd(w)[2][1:].conj().T
    return np.column_stack([v,W@diag_basis(W.T@M@W)])
for d in range(1,5):
    n=2**d; Q=[]
    for _ in range(d):
        r=int(rng.integers(1,n+1)); B=rng.normal(size=(n,r))+1j*rng.normal(size=(n,r)); Q.append(B@B.T)
    S=np.eye(n,dtype=complex)
    for M in Q:
        N=S.T@M@S; P=diag_basis(N); D=np.diag(P.T@N@P)
        cols=[P[:,2*j]+1j*P[:,2*j+1] if abs(D[2*j])>.5 and abs(D[2*j+1])>.5 else (P[:,2*j+1] if abs(D[2*j+1])<.5 else P[:,2*j]) for j in range(P.shape[1]//2)]
        S=S@np.column_stack(cols); S=np.linalg.qr(S)[0]
    v=S[:,0]; res=max(abs(v@M@v) for M in Q); print("d",d,"n",n,"|v|",round(np.linalg.norm(v),6),"max|q_i(v)|",res); assert res<1e-6
print("OK")
