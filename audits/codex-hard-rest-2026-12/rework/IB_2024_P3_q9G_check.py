"""Random-matrix tests. <x,y>=sum x_i conj(y_i)."""
import numpy as np
rng=np.random.default_rng(2); n=5; c=lambda *s: rng.normal(size=s)+1j*rng.normal(size=s)
ip=lambda a,b: np.sum(a*b.conj())
T=c(n,n); th=lambda a,b: a@T@b.conj(); I=np.eye(n)
beta=lambda w: sum(np.conj(th(I[i],w))*I[i] for i in range(n))
x,y=c(n),c(n); l=c(1)[0]
assert np.isclose(th(x,y),ip(x,beta(y))); assert np.allclose(beta(l*x+y),l*beta(x)+beta(y))
# (a) alpha preserves U=span(e1,e2) after unitary change
Q,_=np.linalg.qr(c(n,n)); M=c(n,n); M[2:,:2]=0; A=Q@M@Q.conj().T; As=A.conj().T
print("(a) leak of A* from U^perp:",np.abs(Q[:,:2].conj().T@As@Q[:,2:]).max()); assert np.abs(Q[:,:2].conj().T@As@Q[:,2:]).max()<1e-12
# (b) polarisation reconstructs A from its quadratic form over C; rotation is a real counterexample
q=lambda v: ip(A@v,v); pol=lambda u,v: sum(1j**k*q(u+1j**k*v) for k in range(4))/4
assert np.isclose(pol(x,y),ip(A@x,y)); J=np.array([[0,-1.],[1,0]]); v=rng.normal(size=2); assert abs(J@v@v)<1e-14
# (c) norm identity; real symmetric S from its quadratic form
v=c(n); assert np.isclose(np.linalg.norm(A@v)**2-np.linalg.norm(As@v)**2, ip((As@A-A@As)@v,v))
Rr=rng.normal(size=(n,n)); S=Rr.T@Rr-Rr@Rr.T; a,b=rng.normal(size=(2,n)); Qs=lambda w:w@S@w
assert np.isclose((Qs(a+b)-Qs(a-b))/4,a@S@b)
# (d) normal matrix: eigenvectors orthonormal, shared with adjoint with conjugate eigenvalue
N=Q@np.diag(c(n))@Q.conj().T; w,V=np.linalg.eig(N)
print("(d) ||V*V-I|| =",np.abs(V.conj().T@V-I).max()); assert np.abs(V.conj().T@V-I).max()<1e-10
assert np.allclose(N.conj().T@V,V*w.conj()); print("ALL OK")
