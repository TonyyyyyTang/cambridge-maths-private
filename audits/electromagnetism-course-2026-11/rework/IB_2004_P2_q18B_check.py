"""Blind-audit check, IB/2004/P2/q18B (units mu0 = I = 1 where numerical)."""
import numpy as np, sympy as sp

# 1. Kernel identity curl_r( J/|r-r'| ) = J x (r-r')/|r-r'|^3 for constant J.
x = sp.symbols('x y z', real=True); p = sp.symbols('p q s', real=True); J = sp.Matrix(sp.symbols('J1:4', real=True))
d = sp.Matrix([x[i]-p[i] for i in range(3)]); D = sp.sqrt(d.dot(d)); F = J/D
curl = sp.Matrix([sp.diff(F[2],x[1])-sp.diff(F[1],x[2]), sp.diff(F[0],x[2])-sp.diff(F[2],x[0]), sp.diff(F[1],x[0])-sp.diff(F[0],x[1])])
assert sp.simplify(curl - J.cross(d)/D**3) == sp.zeros(3,1)

# 2. On-axis loop integral, exactly.
a, I, mu = sp.symbols('a I mu', positive=True); z, t = sp.symbols('z t', real=True)
rp = sp.Matrix([a*sp.cos(t), a*sp.sin(t), 0]); sep = sp.Matrix([0,0,z])-rp
integrand = sp.simplify(rp.diff(t).cross(sep))/(a**2+z**2)**sp.Rational(3,2)
assert sp.simplify(sep.dot(sep)-(a**2+z**2)) == 0
B = (mu*I/(4*sp.pi))*integrand.applyfunc(lambda f: sp.integrate(f,(t,0,2*sp.pi)))
assert sp.simplify(B[0]) == 0 and sp.simplify(B[1]) == 0
assert sp.simplify(B[2]-mu*I*a**2/(2*(z**2+a**2)**sp.Rational(3,2))) == 0

# 3. Off-axis loop: finite-difference curl of A against Biot-Savart.
N=4000; th=2*np.pi*np.arange(N)/N; P=np.c_[np.cos(th),np.sin(th),0*th]; dl=np.c_[-np.sin(th),np.cos(th),0*th]*2*np.pi/N
A=lambda r:(dl/np.linalg.norm(r-P,axis=1)[:,None]).sum(0)/(4*np.pi)
BS=lambda r:(np.cross(dl,r-P)/np.linalg.norm(r-P,axis=1)[:,None]**3).sum(0)/(4*np.pi)
h=1e-4; r=np.array([.4,-.3,.7]); G=np.array([(A(r+h*e)-A(r-h*e))/(2*h) for e in np.eye(3)])
c=np.array([G[1,2]-G[2,1],G[2,0]-G[0,2],G[0,1]-G[1,0]])
assert np.allclose(c,BS(r),atol=1e-7)

# 4. Field point INSIDE the current: J = zhat in unit ball. A = zhat(1/2-r^2/6) so curl A = zhat x r/3.
r=np.array([.3,-.2,.4]); u,w=np.polynomial.legendre.leggauss(80); ph=2*np.pi*np.arange(160)/160
U,Ph=np.meshgrid(u,ph,indexing='ij'); W=np.repeat(w[:,None],160,1)*2*np.pi/160
n=np.stack([np.sqrt(1-U**2)*np.cos(Ph),np.sqrt(1-U**2)*np.sin(Ph),U],-1); rn=n@r
L=-rn+np.sqrt(rn**2+1-r@r)                      # distance from r to the surface along n
Apot=(L**2/2*W).sum()/(4*np.pi)                 # int d^3r'/(4 pi|r-r'|)
assert abs(Apot-(.5-r@r/6))<1e-10
E=-((n*L[...,None])*W[...,None]).sum((0,1))/(4*np.pi)
zh=np.array([0,0,1.]); assert np.allclose(np.cross(zh,E),np.cross(zh,r)/3,atol=1e-10)
print("PASS IB/2004/P2/q18B: kernel identity, on-axis field, off-axis curl A, interior point")
