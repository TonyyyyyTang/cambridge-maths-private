import sympy as sp, numpy as np
from numpy.polynomial.legendre import leggauss
from scipy.special import iv
x,y,z,t=sp.symbols('x y z t',real=True); X=(x,y,z)
eps,mu=sp.Rational(7,10),sp.Rational(13,10)
curl=lambda F:sp.Matrix([sp.diff(F[2],y)-sp.diff(F[1],z),sp.diff(F[0],z)-sp.diff(F[2],x),sp.diff(F[1],x)-sp.diff(F[0],y)])
# fields from potentials (so homogeneous eqs hold); J defined by Ampere-Maxwell
A=sp.Matrix([sp.sin(y+2*t)*z,x*sp.cos(z-t),sp.exp(-t)*x*y]); V=x*y*sp.sin(t)+z**2
E=-A.diff(t)-sp.Matrix([sp.diff(V,s) for s in X]); B=curl(A); J=curl(B)/mu-eps*E.diff(t)
S=E.cross(B)/mu; u=eps*E.dot(E)/2+B.dot(B)/(2*mu)
f_ut=sp.lambdify((x,y,z,t),sp.diff(u,t)+J.dot(E),'numpy'); fS=sp.lambdify((x,y,z,t),list(S),'numpy')
g,wg=leggauss(24); g=(g+1)/2; wg=wg/2; T=.37
vol=sum(wg[i]*wg[j]*wg*f_ut(g[i],g[j],g,T) for i in range(24) for j in range(24)).sum()
G,H=np.meshgrid(g,g); WW=np.outer(wg,wg); flux=0
for i in range(3):
    for s,sg in((1.,1),(0.,-1)):
        a=[G,H]; a.insert(i,np.full_like(G,s)); flux+=sg*(WW*fS(*a,T)[i]).sum()
print('unit cube: d/dt U + work =',vol,'  -flux =',-flux); assert abs(vol+flux)<1e-10
# capacitor
r,A0,d,q0,lam,e0,m0=sp.symbols('r A d q0 lambda e0 mu0',positive=True); q=q0*sp.exp(-lam*t); R=sp.sqrt(A0/sp.pi)
Ez=q/(e0*A0); Bth=-m0*lam*q*r/(2*A0)
assert sp.simplify(sp.diff(r*Bth,r)/r-m0*e0*sp.diff(Ez,t))==0
Sr=-Ez*Bth/m0; print('S_r =',sp.simplify(Sr))
out=2*sp.pi*R*d*Sr.subs(r,R); U=e0*Ez**2/2*A0*d
print('outflow =',sp.simplify(out),' -dU/dt - outflow =',sp.simplify(-sp.diff(U,t)-out)); assert sp.simplify(sp.diff(U,t)+out)==0
# exact Maxwell solution E_z ~ I0(lam r/c) e^{-lam t}: S_r tends to the quasi-static result and stays outward
for xR in (0.3,0.1,0.01):     # lam R/c, units c=eps=mu=1, R=1
    rr=0.7; l=xR; N=1/(2*iv(1,l)/l)  # same total charge: mean E = 1
    Ee=N*iv(0,l*rr); Be=-N*iv(1,l*rr); print('lam R/c=',xR,' exact/quasistatic S_r=',-Ee*Be/(l*rr/2))
    assert -Ee*Be>0
print('ALL PASSED')
