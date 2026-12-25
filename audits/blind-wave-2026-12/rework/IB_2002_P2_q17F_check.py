"""Numerical test of the claims on random matrices (standard inner product <x,y>=y^H x)."""
import numpy as np
rng=np.random.default_rng(1)
R=lambda *s: rng.normal(size=s)+1j*rng.normal(size=s)
n=6; H=lambda M:M.conj().T
# invariance lemma, on a NON-normal map preserving W=span(first k columns of Q)
Q,_=np.linalg.qr(R(n,n)); k=2
T=R(n,n); T[k:,:k]=0; A=Q@T@H(Q); W,Wp=Q[:,:k],Q[:,k:]
assert np.allclose(H(Wp)@A@W,0) and np.allclose(H(W)@H(A)@Wp,0)
B=R(n,n); assert np.linalg.norm(H(Wp)@B@W)>1e-3 and np.linalg.norm(H(W)@H(B)@Wp)>1e-3
# normal map with kernel and repeated eigenvalue, eigenvectors found numerically
lam=np.array([0,2+1j,2+1j,-3,1j,1-1j]); U,_=np.linalg.qr(R(n,n)); N=U@np.diag(lam)@H(U)
assert np.allclose(N@H(N),H(N)@N)
for l in lam:
    # kernels of N-l and N*-conj(l): equal orthogonal projections
    def P(M):
        _,s,Vh=np.linalg.svd(M); V=H(Vh)[:,s<1e-9]; return V@H(V)
    p=P(N-l*np.eye(n)); q=P(H(N)-np.conj(l)*np.eye(n))
    assert np.allclose(p,q) and np.allclose(p@N@(np.eye(n)-p),0)
# beta, gamma built from the eigenbasis
r=abs(lam); ph=np.where(r>0,lam/np.where(r>0,r,1),1)
b=U@np.diag(r)@H(U); g=U@np.diag(ph)@H(U)
assert np.allclose(b,H(b)) and np.allclose(g@H(g),np.eye(n)) and np.allclose(b@g,g@b) and np.allclose(b@g,N)
# converse: commuting Hermitian (with negative eigenvalues) and unitary not built as functions of one map
V,_=np.linalg.qr(R(n,n)); h=R(2,2);h=h+H(h); u,_=np.linalg.qr(R(2,2))
from scipy.linalg import block_diag
b=V@block_diag(h,-2*np.eye(2),3*np.eye(2))@H(V)
g=V@block_diag(np.exp(.7j)*np.eye(2),u,np.linalg.qr(R(2,2))[0])@H(V)
assert np.allclose(b@g,g@b); a=b@g
assert np.allclose(a@H(a),H(a)@a) and np.allclose(a@H(a),b@b)
# commuting is needed: Hermitian times unitary in general not normal
b=R(n,n);b=b+H(b);a=b@U; assert np.linalg.norm(a@H(a)-H(a)@a)>1e-3
print("all checks passed")
