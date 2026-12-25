import sympy as sp, numpy as np
from scipy.optimize import brentq, minimize
x,B,z0,K,A,a,lam=sp.symbols('x B z0 K A a lam'); Z,P=sp.symbols('Z P')
def EL(f,z): # residual of d/dx f_P - f_Z on z(x)
    s={P:sp.diff(z,x),Z:z}
    return sp.diff(sp.diff(f,P).subs(s,simultaneous=True),x)-sp.diff(f,Z).subs(s,simultaneous=True)
r=EL((Z-z0)*sp.sqrt(1+P**2),z0-B*sp.cosh(x/B))
assert all(abs(sp.N(r.subs({x:xx,B:b,z0:.3})))<1e-12 for xx in(.2,.7) for b in(-.6,.6))
print("catenary satisfies EL for both signs of B")
r=EL((A+K/(-Z)-A)*sp.sqrt(1+P**2),-sp.sqrt(a**2-x**2))
assert all(abs(sp.N(r.subs({x:xx,a:1.3,K:.7})))<1e-12 for xx in(-.9,.1,.8)); print("semicircle satisfies EL for Phi-lam=-K/z")
# direct minimisation of discretised rope, Phi=z, a=1, L=3; compare with B<0 branch
L=3.;n=60;ds=L/n
u=brentq(lambda u:np.sinh(u)/u-L/2,1e-6,10);b=-1/u;Z0=b*np.cosh(1/b)
def solve(phi,L):
    ds=L/n; mid=lambda q:np.r_[0,np.cumsum(np.sin(q))*ds]
    E=lambda q:(phi((mid(q)[1:]+mid(q)[:-1])/2)).sum()*ds
    c=[{'type':'eq','fun':lambda q:np.cos(q).sum()*ds-2},{'type':'eq','fun':lambda q:np.sin(q).sum()*ds}]
    r=minimize(E,np.linspace(-.9,.9,n),constraints=c,method='SLSQP',options=dict(maxiter=300,ftol=1e-11))
    assert r.success,r.message
    return np.r_[-1,-1+np.cumsum(np.cos(r.x))*ds],mid(r.x)
X,z=solve(lambda z:z,L)
e=np.abs(z-(Z0-b*np.cosh(X/b))).max(); print("rope minimiser vs formula with B=%.5f<0, z0=%.5f: max error %.1e"%(b,Z0,e)); assert e<5e-3
assert abs(2*b*np.sinh(1/b)-L)<1e-9
# V at the two branches (sag/arch): sag lower
print("V sag, arch:",*(np.trapz((Z0*s-b*s*np.cosh(xx/b))*np.cosh(xx/b),xx) for xx in[np.linspace(-1,1,20001)] for s in(1,-1)))
# semicircle: Phi=1/|z|, midpoint rule, L=pi, compare
X,z=solve(lambda z:1/np.maximum(-z,1e-3),np.pi)
e=np.abs(np.hypot(X,z)-1).max(); print("Phi=1/|z|, L=pi a: max | |r|-a | =%.1e, lowest point %.4f"%(e,z.min())); assert e<.05
