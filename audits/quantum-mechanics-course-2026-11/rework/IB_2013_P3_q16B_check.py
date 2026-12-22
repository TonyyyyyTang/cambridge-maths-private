import sympy as sp, numpy as np
from scipy.linalg import expm
x,y,z,t=sp.symbols('x y z t',real=True); h,m=sp.symbols('hbar m',positive=True)
X=(x,y,z)
# generic psi=a+ib, U=u+iv; impose the TDSE for psi_t
a,b,u,v=[sp.Function(n,real=True)(x,y,z,t) for n in 'abuv']
psi=a+sp.I*b; psc=a-sp.I*b
lap=lambda f:sum(sp.diff(f,q,2) for q in X)
Hpsi=-h**2/(2*m)*lap(psi)+(u+sp.I*v)*psi
Hpsc=-h**2/(2*m)*lap(psc)+(u-sp.I*v)*psc
rho=psi*psc
rho_t=(Hpsi/(sp.I*h))*psc+psi*(-Hpsc/(sp.I*h))
j=[h/(2*m*sp.I)*(psc*sp.diff(psi,q)-psi*sp.diff(psc,q)) for q in X]
lhs=rho_t+sum(sp.diff(ji,q) for ji,q in zip(j,X))
assert sp.simplify(sp.expand(lhs-2/h*rho*v))==0
assert sp.simplify(sp.expand((lhs-2/h*rho*v).subs(v,0)))==0
print("local law with complex U (and v=0 case): ok")
# exact 3D first-order coefficient for a moving Gaussian, U=(g+ i s) r^2 - i c
k,g,s,c=sp.symbols('k g s c',real=True); A=sp.symbols('A',positive=True)
f=(2*A/sp.pi)**sp.Rational(3,4)*sp.exp(-A*(x*x+y*y+z*z)); p0=f*sp.exp(sp.I*k*x); p0c=f*sp.exp(-sp.I*k*x)
r2=x*x+y*y+z*z; U=(g+sp.I*s)*r2-sp.I*c; Uc=(g-sp.I*s)*r2+sp.I*c
r1=(-h**2/(2*m)*lap(p0)+U*p0)/(sp.I*h)*p0c-(-h**2/(2*m)*lap(p0c)+Uc*p0c)/(sp.I*h)*p0
def I3(e):
    e=sp.expand(sp.simplify(e/f**2))
    # Gaussian moments
    P=sp.Poly(e,x,y,z); mom=lambda n:0 if n%2 else sp.factorial2(n-1)/(4*A)**(n//2) if n else 1
    return sp.simplify(sum(co*mom(i)*mom(jj)*mom(l) for (i,jj,l),co in P.terms()))
assert I3(f**2)==1
assert sp.simplify(I3(r1)-2/h*I3(f**2*(s*r2-c)))==0
print("3D Gaussian: int rho_1 = (2/hbar) int rho_0 Im U: ok")
# finite-time numerics, hbar=m=1, Im U<0 everywhere
n=300; q=np.linspace(-12,12,n); dx=q[1]-q[0]
W=-0.4/(1+q**2)
H=(np.diag(np.full(n,1/dx**2))-np.diag(np.full(n-1,.5/dx**2),1)-np.diag(np.full(n-1,.5/dx**2),-1)).astype(complex)+np.diag(0.5*q**2+1j*W)
p=np.exp(-(q-1)**2/2+0.7j*q); p/=np.sqrt((abs(p)**2).sum()*dx)
N=lambda w:(abs(w)**2).sum()*dx
d=1e-4; S=expm(-1j*H*d); Sm=expm(1j*H*d)
rate=2*(abs(p)**2*W).sum()*dx
assert abs((N(S@p)-N(Sm@p))/(2*d)-rate)<1e-5
St=expm(-1j*H*0.05); w=p; Ns=[1.0]
for _ in range(200): w=St@w; Ns.append(N(w))
assert all(np.diff(Ns)<0) and Ns[-1]>0
Hc=H-np.diag(1j*W)-0.3j*np.eye(n)
assert abs(N(expm(-1j*Hc*2)@p)-np.exp(-1.2))<1e-9
print("numerics: slope at t=0 %.6f, N(10)=%.6f, strictly decreasing; constant Im U=-G gives exp(-2Gt/hbar): ok"%(rate,Ns[-1]))
print("PASS IB_2013_P3_q16B")
