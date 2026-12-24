import sympy as sp, numpy as np
from scipy.special import hyp1f1
r,l=sp.symbols('r lambda',positive=True)
for N in range(1,7):
    K=l/N;a=sp.Integer(1);f=a
    for n in range(N-1):
        a=a*2*(K*(n+1)-l)/((n+1)*(n+2));f+=a*r**(n+1)
    psi=f*sp.exp(-K*r)
    assert sp.simplify(sp.expand((sp.diff(psi,r,2)+2/r*sp.diff(psi,r)+2*l/r*psi-K**2*psi)*sp.exp(K*r)))==0
    w=sp.expand(f**2);I=lambda k:sum(c*sp.factorial(p[0]+k)/(2*K)**(p[0]+k+1) for p,c in sp.Poly(w,r).terms())
    print(N,"norm int",sp.simplify(I(2)),"<r> =",sp.simplify(I(3)/I(2)),"; nodes",len([x for x in sp.Poly(f.subs(l,1),r).nroots() if abs(sp.im(x))<1e-9]) if N>1 else 0)
    assert sp.simplify(I(3)/I(2)-sp.Rational(3,2)*N**2/l)==0
m,e,ep,h,N=sp.symbols('m e epsilon hbar N',positive=True);lam=m*e**2/(4*sp.pi*ep*h**2)
print("E_N =",sp.simplify(-h**2*(lam/N)**2/(2*m)))
# independent finite-difference spectrum of u=r psi: -u''-(2/r)u = -K^2 u (lambda=1)
from scipy.linalg import eigh_tridiagonal
H=.01;x=np.arange(1,12000)*H
ev=eigh_tridiagonal(2/H**2-2/x,-np.ones(len(x)-1)/H**2,select='i',select_range=(0,3))[0]
print("numerical -K^2:",ev," expected",[-1/k**2 for k in(1,2,3,4)]);assert np.allclose(ev,[-1/k**2 for k in(1,2,3,4)],rtol=2e-3)
print("max of r^2 psi^2: N=1 at",sp.solve(sp.diff(r*sp.exp(-r),r),r)," N=2 at",sp.solve(sp.diff(r*(1-r/2)*sp.exp(-r/2),r),r))
