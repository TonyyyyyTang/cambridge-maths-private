import sympy as sp, numpy as np
s=sp.sqrt
A=sp.Matrix([[3,4,7,13],[-6,-8,-8,-12],[3,4,7,11],[0,2,5,7]]); b=sp.Matrix([4,6,2,9])
Q=sp.Matrix([[1/s(6),0,1/s(3),1/s(2)],[-2/s(6),0,1/s(3),0],[1/s(6),0,1/s(3),-1/s(2)],[0,1,0,0]])
R=sp.Matrix([[3*s(6),4*s(6),5*s(6),8*s(6)],[0,2,5,7],[0,0,2*s(3),4*s(3)],[0,0,0,s(2)]])
z=lambda M: M.applyfunc(sp.simplify)
assert z(Q.T*Q)==sp.eye(4) and z(Q*R)==A
x=A.LUsolve(b); print("x =",list(x)," Q^T b =",list(z(Q.T*b))," det A =",A.det())
assert x==sp.Matrix([sp.Rational(-13,3),1,0,1]) and z(R*x-Q.T*b)==sp.zeros(4,1)
D=sp.diag(-1,1,-1,1)
assert z((Q*D)*(D*R))==A and (Q*D)!=Q; print("second decomposition (sign change) OK")
q,r=np.linalg.qr(np.array(A,dtype=float)); sg=np.sign(np.diag(r))
assert np.allclose(q*sg,np.array(Q,dtype=float)) and np.allclose((r.T*sg).T,np.array(R,dtype=float))
print("LAPACK QR normalised to positive diagonal agrees")
# loss of orthogonality of classical Gram-Schmidt, Hilbert matrix 10x10, vs Givens
n=10; Hm=np.array([[1/(i+j+1) for j in range(n)] for i in range(n)])
G=np.zeros((n,n))
for j in range(n):
    v=Hm[:,j]-G[:,:j]@(G[:,:j].T@Hm[:,j]); G[:,j]=v/np.linalg.norm(v)
T=Hm.copy(); O=np.eye(n)
for p in range(n):
    for k in range(p+1,n):
        d=np.hypot(T[p,p],T[k,p]); c_,s_=T[p,p]/d,T[k,p]/d; g=np.array([[c_,s_],[-s_,c_]])
        T[[p,k]]=g@T[[p,k]]; O[[p,k]]=g@O[[p,k]]
print("|Q^TQ-I|: Gram-Schmidt %.1e, Givens %.1e"%(np.linalg.norm(G.T@G-np.eye(n)),np.linalg.norm(O@O.T-np.eye(n))))
assert np.allclose(O.T@T,Hm) and np.allclose(np.tril(T,-1),0)
