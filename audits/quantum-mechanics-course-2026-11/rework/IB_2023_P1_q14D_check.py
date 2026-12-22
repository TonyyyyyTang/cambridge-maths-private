import numpy as np, sympy as sp
# (a),(b): random Hermitian matrices and states
rng=np.random.default_rng(1)
def herm(n):
    M=rng.normal(size=(n,n))+1j*rng.normal(size=(n,n)); return M+M.conj().T
for _ in range(500):
    n=int(rng.integers(2,7)); A,B=herm(n),herm(n)
    v=rng.normal(size=n)+1j*rng.normal(size=n); v/=np.linalg.norm(v)
    ev=lambda M:np.vdot(v,M@v)
    X=A-ev(A).real*np.eye(n); Y=B-ev(B).real*np.eye(n)
    dA=np.sqrt(ev(A@A).real-ev(A).real**2); dB=np.sqrt(ev(B@B).real-ev(B).real**2)
    com=ev(A@B-B@A); assert abs(com.real)<1e-9
    assert dA*dB>=abs(com)/2-1e-9
    c=(1j*com).real
    f=lambda l:ev((X-1j*l*Y)@(X+1j*l*Y)).real
    l0=-c/(2*dB**2)
    assert abs(f(l0)-(dA**2-c**2/(4*dB**2)))<1e-8 and f(l0)>=-1e-9
    assert all(f(l0+d)>=f(l0)-1e-9 for d in (-1,-.1,.1,1))
# (c)
x=sp.symbols('x',real=True); hb,m,k,mu=sp.symbols('hbar m k mu',positive=True)
x0,p0=sp.symbols('x0 p0',real=True); g=sp.Function('g')(x)
p=lambda u:-sp.I*hb*sp.diff(u,x)
assert sp.simplify(x*p(g)-p(x*g)-sp.I*hb*g)==0
# (d)
al=sp.sqrt(m*k/2)/hb; C=(2*m*k)**sp.Rational(1,8)/(sp.pi*hb)**sp.Rational(1,4); E=hb*sp.sqrt(k/(2*m))
psi=C*sp.exp(-al*x**2)
assert sp.simplify((-hb**2/(2*m)*sp.diff(psi,x,2)+k*x**2*psi-E*psi)/psi)==0
I=lambda u:sp.integrate(sp.simplify(u),(x,-sp.oo,sp.oo))
assert sp.simplify(I(psi**2)-1)==0
x2=I(x**2*psi**2); p2=I(hb**2*sp.diff(psi,x)**2)
assert sp.simplify(x2-1/(4*al))==0 and sp.simplify(p2-hb**2*al)==0
assert sp.simplify(x2*p2-hb**2/4)==0
# general minimiser solves (p-p0)psi = i mu (x-x0) psi, mean values x0,p0, saturates
P=(mu/(sp.pi*hb))**sp.Rational(1,4)*sp.exp(-mu*(x-x0)**2/(2*hb)+sp.I*p0*x/hb)
assert sp.simplify((p(P)-p0*P-sp.I*mu*(x-x0)*P)/P)==0
y=sp.symbols('y',real=True); rho=sp.sqrt(mu/(sp.pi*hb))*sp.exp(-mu*y**2/hb)
J=lambda u:sp.integrate(u,(y,-sp.oo,sp.oo))
assert sp.simplify(J(rho)-1)==0
assert sp.simplify(J(y**2*rho)*J(mu**2*y**2*rho)-hb**2/4)==0
# non-Gaussian states are strictly above the bound (hbar=1)
s=np.linspace(-30,30,200001); h=s[1]-s[0]
for u in (1/np.cosh(s), s*np.exp(-s**2/2), np.exp(-s**4), np.exp(-(0.5+0.3j)*s**2)):
    N=np.sum(abs(u)**2)*h; d=np.gradient(u,h)
    assert np.sqrt(np.sum(s**2*abs(u)**2)*h/N*np.sum(abs(d)**2)*h/N)>0.5+1e-2
print("PASS IB/2023/P1/q14D: uncertainty relation, f minimum, commutator, alpha, C, E, saturation")
