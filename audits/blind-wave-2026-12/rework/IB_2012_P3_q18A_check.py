import sympy as sp, numpy as np
r,th,t,a,b,rho=sp.symbols('r theta t a b rho',positive=True)
U=sp.Function('U')(t)
phi=-U*a**2/(b**2-a**2)*(r+b**2/r)*sp.cos(th)
lap=sp.diff(r*sp.diff(phi,r),r)/r+sp.diff(phi,th,2)/r**2
assert sp.simplify(lap)==0
assert sp.simplify(sp.diff(phi,r).subs(r,a)-U*sp.cos(th))==0
assert sp.simplify(sp.diff(phi,r).subs(r,b))==0
p=-rho*sp.diff(phi,t)
d=p.subs(r,a)-p.subs(r,b)
assert sp.simplify(d-rho*sp.diff(U,t)*a*(b-a)/(b+a)*sp.cos(th))==0
print("linear solution and pressure difference: exact OK")
# Full nonlinear problem: cylinder displaced by X, potential solved by collocation
A,B=1.0,1.8; M=16
T=np.linspace(0,2*np.pi,400,endpoint=False)
def basis(x,y,X):
    z=x+1j*y; F=[];G=[]
    for n in range(1,M+1):
        f=(z/B)**n; g=n/B*(z/B)**(n-1); F.append(f.real);G.append(g)          # grad = conj(f')
        f=(A/(z-X))**n; g=-n/A*(A/(z-X))**(n+1); F.append(f.real);G.append(g)
    return np.array(F).T,np.array(G).T
def solve(X):
    c,s=np.cos(T),np.sin(T); rows=[]
    for x,y in((X+A*c,A*s),(B*c,B*s)):
        _,G=basis(x,y,X); rows.append(G.real*c[:,None]-G.imag*s[:,None])
    return np.linalg.lstsq(np.vstack(rows),np.concatenate([c,0*c]),rcond=None)[0]
def Phi(x,y,X,co):
    F,G=basis(x,y,X); g=G@co; return F@co,g.real,-g.imag
def err(eps,tt=0.9):
    X,V,Vd=eps*np.sin(tt),eps*np.cos(tt),-eps*np.sin(tt); h=1e-4
    q=[]
    for x,y in((X+A*np.cos(T),A*np.sin(T)),(B*np.cos(T),B*np.sin(T))):
        P0,ux,uy=Phi(x,y,X,solve(X))
        dP=(Phi(x,y,X+h,solve(X+h))[0]-Phi(x,y,X-h,solve(X-h))[0])/(2*h)
        q.append(-(Vd*P0+V*V*dP)-0.5*V*V*(ux**2+uy**2))
    ex=q[0]-q[1]; lin=Vd*A*(B-A)/(B+A)*np.cos(T)
    return np.max(abs(ex-lin))/eps**2
es=[err(e) for e in(.04,.02,.01)]
print("nonlinear minus linear pressure difference, divided by eps^2:",es)
assert max(es)/min(es)<1.3
print("ALL OK")
