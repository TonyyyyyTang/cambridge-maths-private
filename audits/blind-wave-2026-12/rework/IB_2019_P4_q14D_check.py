import sympy as sp, mpmath as mp, numpy as np
from scipy.linalg import solve_banded
r,s,a,k,u0=sp.symbols('r s a k u0',positive=True)
D=a*sp.sqrt(s)*sp.cosh(a*sp.sqrt(s))+(k*a-1)*sp.sinh(a*sp.sqrt(s))
U=u0/s-k*a**2*sp.sinh(r*sp.sqrt(s))/(r*s**2*D)
assert sp.simplify(s*U-u0-sp.diff(r*U,r,2)/r)==0
assert sp.simplify((sp.diff(U,r)/k-(u0/s-U-1/s**2)).subs(r,a))==0
q=sp.symbols('q',positive=True)
U0=sp.limit(U,r,0).subs(s,q**2)
ser=sp.series(U0,q,0,1).removeO()
assert sp.simplify(ser.coeff(q,-4)+1)==0
assert sp.simplify(ser.coeff(q,-2)-(u0+a/(3*k)+a**2/6))==0
assert sp.simplify(ser.coeff(q,-3))==0 and sp.simplify(ser.coeff(q,-1))==0
print("transform satisfies ODE+BC; Laurent coefficients at s=0: OK")
# direct finite-difference solution of the PDE for v=ru (Crank-Nicolson), independent of transforms
def fd(A,K,u00,T,N=400,nt=4000):
    h=A/N; dt=T/nt; x=np.linspace(0,A,N+1); v=x*u00
    # BC: v_r(a)/(kA) - v(a)/(k A^2) = u0 - t - v(a)/A  -> v_r = beta v + g(t)
    be=1/A-K; g=lambda t:K*A*(u00-t); lam=dt/h**2
    ab=np.zeros((3,N+1)); ab[1,:]=1+lam; ab[0,1:]=-lam/2; ab[2,:-1]=-lam/2
    ab[1,0]=1; ab[0,1]=0
    ab[2,N-1]=-lam; ab[1,N]=1+lam-lam*h*be
    for n in range(nt):
        t=n*dt; b=v.copy()
        b[1:-1]+=lam/2*(v[2:]-2*v[1:-1]+v[:-2]); b[0]=0
        b[-1]+=lam*(v[-2]-v[-1]+h*(be*v[-1]+g(t)))+lam*h*g(t+dt)
        v=solve_banded((1,1),ab,b)
    return (8*v[1]-v[2])/(6*h)   # v = c r + O(r^3)
for A,K,u00,T in ((1,2,5,4),(1.5,.6,2,12)):
    f=fd(A,K,u00,T); g=u00-T+A/(3*K)+A*A/6
    print("a,k=",A,K,"FD",f,"formula",g); assert abs(f-g)<2e-3
Un=sp.lambdify(s,U0.subs(q,sp.sqrt(s)).subs({a:1,k:2,u0:5}),'mpmath')
mp.mp.dps=25
v=mp.invertlaplace(Un,6,method='talbot'); print("Talbot t=6:",v,"formula",5-6+mp.mpf(1)/3); assert abs(v-(mp.mpf(1)/3-1))<1e-6
assert abs(mp.invertlaplace(lambda z:1/z**2,2.7)-2.7)<1e-10
print("ALL OK")
