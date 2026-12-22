import sympy as sp, numpy as np
x,y,z,t=sp.symbols('x y z t',real=True); X=(x,y,z)
e0,m0,I,r,sg,s,L=sp.symbols('epsilon0 mu0 I r sigma s L',positive=True)
def curl(F): return sp.Matrix([F[2].diff(y)-F[1].diff(z),F[0].diff(z)-F[2].diff(x),F[1].diff(x)-F[0].diff(y)])
def div(F): return sum(F[i].diff(X[i]) for i in range(3))
# identity for arbitrary E,B, with time derivatives supplied by the vacuum equations
E=sp.Matrix([sp.Function('E%d'%i)(x,y,z) for i in range(3)])
B=sp.Matrix([sp.Function('B%d'%i)(x,y,z) for i in range(3)])
Et=curl(B)/(m0*e0); Bt=-curl(E)
assert sp.expand((e0*E.dot(Et)+B.dot(Bt)/m0+div(E.cross(B))/m0).doit())==0
# integral form, numerically, for two superposed non-parallel waves in a box (units eps0=mu0=1)
def fields(p,tt):
    a=np.sin(p[2]-tt); b=np.cos(2*(p[0]-tt)+.3); o=0*a
    return np.array([a,b,o]), np.array([o,a,b])
g,wt=np.polynomial.legendre.leggauss(24); lo=np.array([.1,-.2,.3]); hi=np.array([1.3,.9,1.8])
P=[(hi[i]-lo[i])/2*g+(hi[i]+lo[i])/2 for i in range(3)]; W=[(hi[i]-lo[i])/2*wt for i in range(3)]
G=np.array(np.meshgrid(*P,indexing='ij')); WW=np.einsum('i,j,k->ijk',*W)
def U(tt):
    e,b=fields(G,tt); return .5*np.sum(((e**2).sum(0)+(b**2).sum(0))*WW)
t0,h=.7,1e-4; lhs=(U(t0+h)-U(t0-h))/(2*h); rhs=0
for i in range(3):
    j,k=[q for q in range(3) if q!=i]; ww=np.outer(W[j],W[k])
    for v,sgn in ((lo[i],-1),(hi[i],1)):
        q=[0]*3; q[j],q[k]=np.meshgrid(P[j],P[k],indexing='ij'); q[i]=np.full_like(q[j],v)
        e,b=fields(np.array(q),t0); rhs-=sgn*np.sum(np.cross(e,b,axis=0)[i]*ww)
assert abs(lhs-rhs)<1e-6 and abs(rhs)>1e-2
# wire
J=I/(sp.pi*r**2); Ez=J/sg
Bphi=lambda R: m0*sp.integrate(J*2*sp.pi*s,(s,0,R))/(2*sp.pi*R)
S=sp.Matrix([0,0,Ez]).cross(sp.Matrix([0,Bphi(r),0]))/m0      # components (r,phi,z)
assert sp.simplify(S[0]+I**2/(2*sp.pi**2*r**3*sg))==0 and S[1]==S[2]==0
flux=sp.simplify(-S[0]*2*sp.pi*r); R1=1/(sg*sp.pi*r**2)
joule=sp.integrate(J**2/sg*2*sp.pi*s,(s,0,r))
assert sp.simplify(flux-I**2*R1)==0 and sp.simplify(flux-joule)==0
print("PASS: Poynting identity (differential and integral), wire flux = I^2/(pi r^2 sigma) = I^2 R = Joule heating")
