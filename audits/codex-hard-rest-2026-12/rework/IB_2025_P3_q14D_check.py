import sympy as sp, numpy as np
from scipy.integrate import quad,dblquad
x,y,z,X,Y,Z=sp.symbols('x y z X Y Z',real=True)
r1=sp.sqrt((x-X)**2+(y-Y)**2+(z-Z)**2); r2=sp.sqrt((x-X)**2+(y-Y)**2+(z+Z)**2)
psi=(1/r2-1/r1)/(4*sp.pi)
lap=sum(sp.diff(psi,s,2) for s in (x,y,z)); assert sp.simplify(lap)==0
assert sp.simplify(psi.subs(z,0))==0
K=sp.simplify(-sp.diff(psi,z).subs(z,0)); assert sp.simplify(K-Z/(2*sp.pi*r1.subs(z,0)**3))==0
# unit source: flux through small sphere about x0=(0.3,-0.2,0.8)
g=[sp.lambdify((x,y,z),sp.diff(psi,s).subs({X:.3,Y:-.2,Z:.8})) for s in (x,y,z)]
def fl(ph,th,e=.2):
    n=(np.sin(th)*np.cos(ph),np.sin(th)*np.sin(ph),np.cos(th))
    P=(.3+e*n[0],-.2+e*n[1],.8+e*n[2]); return sum(gi(*P)*ni for gi,ni in zip(g,n))*e*e*np.sin(th)
F=dblquad(fl,0,np.pi,0,2*np.pi)[0]; print("flux out of small sphere",F); assert abs(F-1)<1e-7
def phi(a,b,c):
    return dblquad(lambda t,s:s*c/(2*np.pi)*((s*np.cos(t)-a)**2+(s*np.sin(t)-b)**2+c*c)**-1.5,0,1,0,2*np.pi,epsabs=1e-11,epsrel=1e-11)[0]
for c in (.1,.7,3.): 
    v=phi(0,0,c); w=1-c/np.sqrt(1+c*c); print("z",c,v,w); assert abs(v-w)<1e-8
h=.02;P=np.array([.6,.3,.5]);L=sum(phi(*(P+h*e))+phi(*(P-h*e))-2*phi(*P) for e in np.eye(3))/h**2
print("FD Laplacian",L); assert abs(L)<5e-3
print("near-boundary inside/outside",phi(.5,0,.01),phi(1.5,0,.01)); assert abs(phi(.5,0,.01)-1)<.03 and phi(1.5,0,.01)<.03
print("PASS")
