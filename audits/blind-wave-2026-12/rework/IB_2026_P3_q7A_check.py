# Lab-frame potential with a moving centre; all derivatives symbolic, then tested at random surface points.
import sympy as sp, numpy as np
t,a,rho=sp.symbols('t a rho',positive=True)
x=sp.symbols('x y z',real=True); v=sp.symbols('v0:3'); w=sp.symbols('w0:3')
X=[x[i]-(v[i]*t+w[i]*t**2/2) for i in range(3)]; V=[v[i]+w[i]*t for i in range(3)]   # centre at 0, velocity v, acceleration w at t=0
R=sp.sqrt(sum(q*q for q in X)); printed=a**3/(2*R**3)*sum(p*q for p,q in zip(V,X))
args=(*x,*v,*w,a,rho); f=lambda e:sp.lambdify(args,e.subs(t,0),'numpy')
rng=np.random.default_rng(0); vv,ww=rng.normal(size=(2,3)); aa,rr=1.7,0.9; tail=(*vv,*ww,aa,rr)
mu,gw=np.polynomial.legendre.leggauss(12); ph=np.arange(24)*2*np.pi/24
M,P=np.meshgrid(mu,ph,indexing='ij'); S=np.sqrt(1-M**2); n=np.array([S*np.cos(P),S*np.sin(P),M]); W=gw[:,None]*np.ones_like(P)*2*np.pi/24
Vn=np.tensordot(vv,n,1); Wn=np.tensordot(ww,n,1)
for conv in (1,-1):
    Phi=conv*printed; g=[Phi.diff(q) for q in x]
    un=sum(f(g[i])(*(aa*n),*tail)*n[i] for i in range(3))
    print('u=%+d*grad(printed phi): max|u.n-V.n| = %.2e, max|u.n+V.n| = %.2e'%(conv,abs(un-Vn).max(),abs(un+Vn).max()))
    p=f(-rho*(Phi.diff(t)+sum(q*q for q in g)/2))(*(aa*n),*tail)
    F=np.array([-(p*n[i]*W).sum()*aa**2 for i in range(3)])
    print('   force / (2 pi rho a^3 Vdot/3) =',F/(2*np.pi*rr*aa**3*ww/3))
claim=rr*aa/2*Wn+rr/8*(9*Vn**2-5*vv@vv)
print('surface pressure claim: max error %.2e'%abs(p-claim).max())
r,th,U=sp.symbols('r theta U',positive=True); q=-a**3*U*sp.cos(th)/(2*r**2)
ke=sp.integrate(sp.integrate(sp.expand(rho/2*(q.diff(r)**2+(q.diff(th)/r)**2)*2*sp.pi*r**2*sp.sin(th)),(th,0,sp.pi)),(r,a,sp.oo))
print('added mass from kinetic energy 2T/U^2 =',sp.simplify(2*ke/U**2))
