"""Vertical boundary-value problem solved by finite differences, plus residuals and resonance."""
import numpy as np, sympy as sp
x,z,t=sp.symbols('x z t',real=True); k,w,g,h,e=sp.symbols('k omega g h epsilon',positive=True)
D=w**2*sp.cosh(k*h)-g*k*sp.sinh(k*h)
eta=e*w*sp.sin(w*t)*sp.cos(k*x)/D
phi=e*sp.cos(w*t)*sp.cos(k*x)*(g*sp.cosh(k*z)+w**2/k*sp.sinh(k*z))/D
Z=lambda s: sp.simplify(s.rewrite(sp.exp))==0
assert Z(sp.diff(phi,x,2)+sp.diff(phi,z,2))
assert Z(sp.diff(phi,z).subs(z,0)-sp.diff(eta,t))
assert Z(sp.diff(phi,t).subs(z,0)+g*eta)
assert Z(sp.diff(phi,z).subs(z,-h)-e*sp.cos(w*t)*sp.cos(k*x))
print("Laplace, both linearised surface conditions and bed condition: residuals 0")
# independent: F''=k^2F, gF'(0)=w^2F(0), F'(-h)=1 ; amplitude eta: F(0)w/g (phi=F cos wt => eta = w F(0) sin wt/g)
def fd(K,W,G,H,N=4000):
    d=H/N; import scipy.sparse as s, scipy.sparse.linalg as l
    A=s.lil_matrix((N+1,N+1)); b=np.zeros(N+1)
    for i in range(1,N): A[i,i-1]=A[i,i+1]=1; A[i,i]=-2-(K*d)**2
    A[0,0]=-2-(K*d)**2;A[0,1]=2;b[0]=2*d          # ghost node F'(-h)=1
    A[N,N]=-2-(K*d)**2+2*d*W*W/G;A[N,N-1]=2       # ghost node gF'=w^2F
    return W/G*l.spsolve(A.tocsr(),b)[N]
for K,W,G,H in [(1,2,9.8,1),(1,4,9.8,1),(2.5,1,9.8,.3),(.7,3,1,2)]:
    ex=W/(W*W*np.cosh(K*H)-G*K*np.sinh(K*H)); n=fd(K,W,G,H); print(K,W,G,H,"FD",n,"formula",ex); assert abs(n-ex)<1e-4*abs(ex)
# resonance: eta''+w^2 eta = -eps w sin wt/cosh kh  has  eps t cos wt/(2cosh kh)
r=e*t*sp.cos(w*t)/(2*sp.cosh(k*h)); assert sp.simplify(sp.diff(r,t,2)+w**2*r+e*w*sp.sin(w*t)/sp.cosh(k*h))==0
print("secular solution at resonance verified")
