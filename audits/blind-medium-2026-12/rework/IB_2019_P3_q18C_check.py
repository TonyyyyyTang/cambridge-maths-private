"""Dispersion relation from the linear system, an independent vertical BVP solve, and mode enumeration."""
import sympy as sp, numpy as np
from scipy.linalg import solve_banded
x,y,z,h,g,r1,r2,k,w=sp.symbols('x y z h g rho1 rho2 k omega',positive=True)
# unknowns A,B,eta0; d/dt = -i w
M=sp.Matrix([[-k*sp.sinh(k*h),0,sp.I*w],[0,k*sp.sinh(k*h),sp.I*w],[-sp.I*w*r1*sp.cosh(k*h),sp.I*w*r2*sp.cosh(k*h),(r1-r2)*g]])
W=sp.symbols('W'); d=sp.simplify(M.det()/(k*sp.sinh(k*h))); sol=sp.solve(sp.expand(d).subs(w,sp.sqrt(W)),W)
assert len(sol)==1 and sp.simplify((sol[0]-(r2-r1)/(r1+r2)*g*k*sp.tanh(k*h)).rewrite(sp.exp))==0; print("determinant gives the stated omega^2: OK")
mm,n=sp.symbols('m n',integer=True,nonnegative=True); K=sp.pi/(2*h)
f=sp.cos(mm*K*x)*sp.cos(n*K*y)
assert sp.simplify(f.diff(x,2)+f.diff(y,2)+K**2*(mm**2+n**2)*f)==0
assert all(sp.simplify(f.diff(q).subs(q,c))==0 for q in (x,y) for c in (0,2*h)); print("wall conditions and k^2=(m^2+n^2)pi^2/4h^2: OK")
def phi0(kk,N=4000):   # phi''=k^2 phi on (0,1), phi'(1)=0, phi'(0)=-1; returns phi(0)  (second-order FD)
    dz=1/N; ab=np.zeros((3,N+1)); ab[1]=-2-(kk*dz)**2; ab[0,1:]=1; ab[2,:-1]=1; ab[0,1]=2; ab[2,N-1]=2
    rhs=np.zeros(N+1); rhs[0]=-2*dz; return solve_banded((1,1),ab,rhs)[0]
R1,R2=.3,1.0
modes=sorted((np.pi/2*np.hypot(a,b),a,b) for a in range(4) for b in range(4) if a+b)
for kk,a,b in modes[:6]:
    c=phi0(kk)      # phi1(0)=-c*eta_t, phi2(0)=+c*eta_t -> (r1+r2) c eta_tt = -(r2-r1) g eta
    w2=(R2-R1)/((R1+R2)*c); ex=(R2-R1)/(R1+R2)*kk*np.tanh(kk); print((a,b),"omega^2 h/g numeric",round(w2,6),"formula",round(ex,6)); assert abs(w2/ex-1)<1e-5
assert {m[1:] for m in modes[:2]}=={(1,0),(0,1)} and modes[2][0]>modes[1][0]+.1
print("tanh(pi/2) =",np.tanh(np.pi/2))
