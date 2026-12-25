import sympy as sp, numpy as np
r,t,a,b=sp.symbols('r theta a b',positive=True); n=sp.symbols('n',integer=True,positive=True)
L=lambda f: sp.diff(r*sp.diff(f,r),r)/r+sp.diff(f,t,2)/r**2
for f in (r**n*sp.cos(n*t),r**n*sp.sin(n*t),r**-n*sp.cos(n*t),r**-n*sp.sin(n*t),sp.log(r)): assert sp.simplify(L(f))==0
phi=1+sp.log(r/a)/sp.log(b/a)
assert sp.simplify(L(phi))==0 and sp.simplify(phi.subs(r,a))==1 and sp.simplify(phi.subs(r,b))==2
# general radial solution for n=0 and n=3
F=sp.Function('F'); 
print(sp.dsolve(r*sp.diff(r*sp.diff(F(r),r),r),F(r))); print(sp.dsolve(r*sp.diff(r*sp.diff(F(r),r),r)-9*F(r),F(r)))
# independent finite-difference solution of the 2D annulus problem (a=1,b=3), no symmetry assumed
import scipy.sparse as S, scipy.sparse.linalg as sl
A,B,N,M=1.,3.,80,32; h=(B-A)/N; k=2*np.pi/M; R=A+h*np.arange(N+1)
idx=lambda i,j:(i-1)*M+j%M
mat=S.lil_matrix(((N-1)*M,)*2); rhs=np.zeros((N-1)*M)
for i in range(1,N):
  for j in range(M):
    q=idx(i,j); cp=(R[i]+h/2)/R[i]/h**2; cm=(R[i]-h/2)/R[i]/h**2; c=1/R[i]**2/k**2
    mat[q,q]=-cp-cm-2*c; mat[q,idx(i,j+1)]+=c; mat[q,idx(i,j-1)]+=c
    if i<N-1: mat[q,idx(i+1,j)]+=cp
    else: rhs[q]-=2*cp
    if i>1: mat[q,idx(i-1,j)]+=cm
    else: rhs[q]-=1*cm
u=sl.spsolve(mat.tocsr(),rhs).reshape(N-1,M)
err=abs(u-(1+np.log(R[1:N]/A)/np.log(B/A))[:,None]).max(); print("FD max error",err); assert err<1e-3
print("ALL OK")
