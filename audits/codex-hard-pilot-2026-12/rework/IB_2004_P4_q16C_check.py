import numpy as np, sympy as sp
from scipy.integrate import quad
def G(x,xi,k):
    a,b=min(x,xi),max(x,xi)
    if k==0: return xi*a*(b-1)/x
    return xi*np.sin(k*a)*np.sin(k*(b-1))/(k*x*np.sin(k))
y=lambda x,k:(x*x-1)/6 if k==0 else (1-np.sin(k*x)/(x*np.sin(k)))/k**2
# 1. each branch solves the homogeneous equation; jump of G' is 1; G continuous; G(1)=0; finite at 0
x,xi,k=sp.symbols('x xi k',positive=True)
L=xi*sp.sin(k*x)*sp.sin(k*(xi-1))/(k*x*sp.sin(k)); U=xi*sp.sin(k*xi)*sp.sin(k*(x-1))/(k*x*sp.sin(k))
op=lambda g:sp.diff(g,x,2)+2/x*sp.diff(g,x)+k**2*g
assert sp.simplify(op(L))==0 and sp.simplify(op(U))==0
assert sp.simplify((U-L).subs(x,xi))==0
assert sp.simplify(sp.expand_trig(sp.diff(U-L,x).subs(x,xi))-1)==0
assert U.subs(x,1)==0 and sp.limit(L,x,0).is_finite is not False
# 2. integral of G against 1 equals stated y (independent quadrature), including k=0, k negative, k>pi
for kk in (0,.7,-2.,4.,11.3):
    for xx in (.05,.4,.93):
        v=quad(lambda s:G(xx,s,kk),0,xx)[0]+quad(lambda s:G(xx,s,kk),xx,1)[0]
        assert abs(v-y(xx,kk))<1e-9,(kk,xx,v,y(xx,kk))
# 3. finite-difference solve of the BVP for H=xy (no Green function used)
n=2000;h=1/n;X=np.linspace(0,1,n+1)[1:-1]
for kk in (.7,4.):
    A=np.diag(np.full(n-1,-2/h**2+kk**2))+np.diag(np.full(n-2,1/h**2),1)+np.diag(np.full(n-2,1/h**2),-1)
    assert np.max(abs(np.linalg.solve(A,X)/X-y(X,kk)))<1e-4
# 4. k=n pi: solvability integral of x sin(n pi x) is non-zero
for m in (1,2,3): assert abs(quad(lambda s:s*np.sin(m*np.pi*s),0,1)[0]-(-1)**(m+1)/(m*np.pi))<1e-12
print("q16C: all checks passed")
