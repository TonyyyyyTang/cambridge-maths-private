import sympy as sp, numpy as np
a,c=sp.symbols('a c',positive=True); b=sp.symbols('b',real=True)
J=sp.Matrix([[0,1],[-1,0]]);T=sp.Matrix([[a,b],[0,c]])
E=sp.simplify(J.inv()*T*J*T.inv())
assert sp.simplify(E-sp.Matrix([[c/a,-b/a],[-b/a,(a**2+b**2)/(a*c)]])).is_zero_matrix
sol=sp.solve([sp.together(e) for e in (E.T*E-sp.eye(2))],[b,c],dict=True); print('orthogonal iff',sol)
assert sol==[{b:0,c:a}]
rng=np.random.default_rng(0)
def qr(A):
    n=len(A);B=np.zeros((n,n));C=np.zeros((n,n))
    for j in range(n):
        v=A[:,j].copy()
        for i in range(j): C[i,j]=B[:,i]@v; v-=C[i,j]*B[:,i]
        C[j,j]=np.linalg.norm(v);B[:,j]=v/C[j,j]
    return B,C
for n in range(1,5):
    K=np.kron(np.eye(n),[[0,1],[-1,0]])
    for _ in range(20):
        X=rng.normal(size=(2*n,2*n)); A=X-K@X@K   # commutes with K since K^2=-1
        assert np.allclose(K@A,A@K)
        B,C=qr(A)
        assert np.allclose(B@C,A) and np.allclose(B.T@B,np.eye(2*n)) and (np.diag(C)>0).all() and np.allclose(C,np.triu(C))
        assert np.allclose(K@C,C@K) and np.allclose(K@B,B@K)
        M=np.linalg.inv(K)@C@K@np.linalg.inv(C); assert np.allclose(M,np.eye(2*n))
    # negative control: generic A does not give commuting C
    B,C=qr(rng.normal(size=(2*n,2*n))); assert not np.allclose(K@C,C@K)
# block homomorphism/group property
n=3;mask=np.triu(np.ones((n,n))).repeat(2,0).repeat(2,1)
S,R=[rng.normal(size=(6,6))*mask for _ in 'ab']; Si=np.linalg.inv(S)
assert np.allclose((S@R)*(1-mask),0) and np.allclose(Si*(1-mask),0)
for i in range(n):
    s=slice(2*i,2*i+2); assert np.allclose((S@R)[s,s],S[s,s]@R[s,s]) and np.allclose(Si[s,s],np.linalg.inv(S[s,s]))
print('all passed')
