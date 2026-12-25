import numpy as np, sympy as sp
# flux identity and mean value property, exactly, for non-polynomial/polynomial harmonic functions
x,y,z,r,t,f=sp.symbols('x y z r t f',real=True)
for psi in [x**3-3*x*y**2+2*x*y-5, x**4-6*x**2*y**2+y**4+y]:
    assert sp.expand(sp.diff(psi,x,2)+sp.diff(psi,y,2))==0
    a,b=sp.Rational(3,10),sp.Rational(-7,10)
    av=sp.integrate(sp.expand(psi.subs({x:a+r*sp.cos(t),y:b+r*sp.sin(t)},simultaneous=True)),(t,0,2*sp.pi))/(2*sp.pi)
    print("2D sphere mean - centre:",sp.simplify(av-psi.subs({x:a,y:b})))
    assert sp.simplify(av-psi.subs({x:a,y:b}))==0
def sph(F,c,R,m=60):
    u,w=np.polynomial.legendre.leggauss(m); ph=2*np.pi*np.arange(2*m)/(2*m)
    U,PH=np.meshgrid(u,ph,indexing='ij'); s=np.sqrt(1-U**2)
    return (w[:,None]*F(c[0]+R*s*np.cos(PH),c[1]+R*s*np.sin(PH),c[2]+R*U)).sum()/(2*2*m)
F=lambda X,Y,Z:1/np.sqrt((X-2)**2+Y**2+Z**2)+np.exp(X)*np.cos(Y)
c=(.2,-.3,.4); e=sph(F,c,1.)-F(*c); print("3D sphere mean - centre:",e); assert abs(e)<1e-12
G=lambda X,Y,Z:X**2+Y**2+Z**2   # Laplacian 6: average must exceed centre by R^2
print("non-harmonic control:",sph(G,c,1.)-G(*c))
# max/min principle on unit disc
R_,T_=np.meshgrid(np.linspace(0,.99,200),np.linspace(0,2*np.pi,721)); H=lambda X,Y:np.exp(X)*np.cos(Y)+X*Y
b=H(np.cos(T_[:,0]),np.sin(T_[:,0])); i=H(R_*np.cos(T_),R_*np.sin(T_))
print("max in/boundary",i.max(),b.max(),"min in/boundary",i.min(),b.min()); assert i.max()<b.max() and i.min()>b.min()
# continuity up to the boundary is needed: Poisson kernel is harmonic, radial limits 0 except at (1,0)
pk=(1-x**2-y**2)/((x-1)**2+y**2); assert sp.simplify(sp.diff(pk,x,2)+sp.diff(pk,y,2))==0; print("Poisson kernel harmonic, value 1 at centre; OK")
