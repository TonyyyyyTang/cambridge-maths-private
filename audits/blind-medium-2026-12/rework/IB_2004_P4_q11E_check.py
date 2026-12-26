import numpy as np
rng=np.random.default_rng(4)
def rc(n): return rng.normal(size=(n,n))+1j*rng.normal(size=(n,n))
def herm(n): X=rc(n); return X+X.conj().T
def isH(X): return np.allclose(X,X.conj().T,atol=1e-8)
# (i) deflation construction from the proof (no use of eigh)
def basis(a):
    n=len(a)
    if n==0: return np.zeros((0,0),complex)
    w,v=np.linalg.eig(a); x=v[:,0]/np.linalg.norm(v[:,0])
    q,_=np.linalg.qr(np.column_stack([x,rc(n)[:,:n-1]])); W=q[:,1:]
    return np.column_stack([x,W@basis(W.conj().T@a@W)])
for n in range(1,6):
    a=herm(n); U=basis(a); D=U.conj().T@a@U
    assert np.allclose(U.conj().T@U,np.eye(n)) and np.allclose(D,np.diag(np.diag(D))) and np.allclose(np.diag(D).imag,0)
# repeated eigenvalue
Q,_=np.linalg.qr(rc(4)); a=Q@np.diag([2,2,2,5])@Q.conj().T; U=basis(a); D=U.conj().T@a@U
assert np.allclose(D,np.diag(np.diag(D)))
print("(i) orthonormal eigenbasis built by the inductive proof: ok")
# (ii)
for _ in range(200):
    n=rng.integers(2,5); a,b=herm(n),herm(n)
    if rng.random()<.5: b=a@a-3*a+2*np.eye(n)
    assert isH(a@b)==np.allclose(a@b,b@a,atol=1e-8)
print("(ii) alpha beta Hermitian <=> commute: ok on 200 pairs")
# (iii) search for Hermitian square roots by least squares from random starts; all PD ones coincide
from scipy.optimize import least_squares
def mk(p,n):
    X=np.zeros((n,n),complex); k=0
    for i in range(n):
        X[i,i]=p[k];k+=1
        for j in range(i): X[i,j]=p[k]+1j*p[k+1]; X[j,i]=p[k]-1j*p[k+1]; k+=2
    return X
for spec in ([1,4,9],[2,2,7],[3,3,3]):
    n=3;Q,_=np.linalg.qr(rc(n)); a=Q@np.diag(spec)@Q.conj().T; b0=Q@np.diag(np.sqrt(spec))@Q.conj().T
    pd=other=0
    for trial in range(80):
        # random Hermitian starts are almost never positive-definite, so half the starts are X X^* + I/10
        X=rc(n); S0=(X@X.conj().T/2+np.eye(n)/10) if trial%2 else X+X.conj().T
        p0=[]
        for i in range(n):
            p0.append(S0[i,i].real)
            for j in range(i): p0+=[S0[i,j].real,S0[i,j].imag]
        assert np.allclose(mk(p0,n),S0)
        f=lambda p:(lambda E:np.r_[E.real.ravel(),E.imag.ravel()])(mk(p,n)@mk(p,n)-a)
        s=least_squares(f,p0,xtol=1e-14,ftol=1e-14,gtol=1e-14)
        if np.linalg.norm(s.fun)>1e-9: continue
        b=mk(s.x,n)
        if np.linalg.eigvalsh(b).min()>0: pd+=1; assert np.allclose(b,b0,atol=1e-6)
        else: other+=1
    print("(iii) spectrum",spec,": PD roots found",pd,"(all equal), non-PD Hermitian roots",other); assert pd>0
print("ALL PASSED")
