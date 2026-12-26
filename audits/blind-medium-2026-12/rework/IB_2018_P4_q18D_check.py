"""Deep square tank: symbolic residuals of linear problem; numerical 1/e depth; separate finite-difference eigenvalue check."""
import sympy as sp, numpy as np
x,y,z,t=sp.symbols('x y z t',real=True);a,g,e=sp.symbols('a g epsilon',positive=True)
m,n=sp.symbols('m n',integer=True,nonnegative=True)
def test(m,n):
    k=sp.pi*sp.sqrt(m**2+n**2)/a;w=sp.sqrt(g*k);C=sp.cos(m*sp.pi*x/a)*sp.cos(n*sp.pi*y/a)
    eta=e*C*sp.cos(w*t);phi=-e*w/k*C*sp.sin(w*t)*sp.exp(k*z)
    res=[phi.diff(x,2)+phi.diff(y,2)+phi.diff(z,2),phi.diff(x).subs(x,0),phi.diff(x).subs(x,a),phi.diff(y).subs(y,0),phi.diff(y).subs(y,a),
         eta.diff(t)-phi.diff(z).subs(z,0),phi.diff(t).subs(z,0)+g*eta,eta.diff(t).subs(t,0),phi.subs(t,0)]
    assert all(sp.simplify(q)==0 for q in res),res
    return k,w,phi
for mn in [(1,0),(0,2),(2,3),(3,4)]: k,w,phi=test(*mn)
print("residuals 0; mode (3,4): k =",k,", omega^2 =",sp.simplify(w**2))
sp_=sp.sqrt(sum(phi.diff(v)**2 for v in (x,y,z)))
f=sp.lambdify(z,sp_.subs({a:1,g:1,e:1,x:.13,y:.27,t:.4}))
d=1/(5*np.pi);print("speed ratio at depth a/(5 pi):",f(-d)/f(0),"  1/e =",np.exp(-1));assert abs(f(-d)/f(0)-np.exp(-1))<1e-12
# independent: Neumann Laplacian eigenvalues by finite volumes -> frequencies
N=400;D=(np.diag([1.]+[2.]*(N-2)+[1.])-np.diag(np.ones(N-1),1)-np.diag(np.ones(N-1),-1))*N*N
lam=np.linalg.eigvalsh(D);k34=np.sqrt(lam[3]+lam[4]);print("FD Neumann k_34 a/pi =",k34/np.pi,"(expect 5)");assert abs(k34/np.pi-5)<1e-3
