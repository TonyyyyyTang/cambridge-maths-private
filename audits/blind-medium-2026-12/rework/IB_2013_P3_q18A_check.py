"""Solve both layer problems by an independent finite-volume computation and test the formulas in SymPy."""
import sympy as sp, numpy as np
y,h,a,b,m,r,g,s=sp.symbols('y h alpha beta mu rho g s',positive=True); G=r*g*s
u=G*y*(2*h-y)/(2*m); assert sp.simplify(m*u.diff(y,2)+G)==0 and u.subs(y,0)==0 and u.diff(y).subs(y,h)==0
assert sp.simplify(sp.integrate(u,(y,0,h))-G*h**3/3/m)==0; print("one layer, flux: OK")
u1=G*y*(2*(1+a)*h-y)/(2*m); u2=G/(2*m)*((1+2*a)*h**2+(y-h)*((1+2*a)*h-y)/b)
res=[m*u1.diff(y,2)+G,b*m*u2.diff(y,2)+G,u1.subs(y,0),(u1-u2).subs(y,h),(m*u1.diff(y)-b*m*u2.diff(y)).subs(y,h),u2.diff(y).subs(y,(1+a)*h)]
assert all(sp.simplify(c)==0 for c in res); assert sp.simplify(u1.subs(a,0)-u)==0
assert sp.simplify((u2-G*y*(2*(1+a)*h-y)/(2*m)).subs(b,1))==0; print("two layers: ODEs, all conditions, limits alpha->0 and beta=1: OK")
def num(al,be,n=400):          # weak form (P1 elements), h=mu=G=1: interface conditions are not imposed by hand
    N=[n,n]; Y=np.r_[np.linspace(0,1,n+1),np.linspace(1,1+al,n+1)[1:]]; K=np.zeros((2*n+1,)*2); F=np.zeros(2*n+1)
    for i in range(2*n):
        d=Y[i+1]-Y[i]; k=(1 if i<n else be)/d; K[i:i+2,i:i+2]+=k*np.array([[1,-1],[-1,1]]); F[i:i+2]+=d/2
    return Y,np.r_[0,np.linalg.solve(K[1:,1:],F[1:])]
for al,be in ((.5,3),(2,.2),(1,1)):
    Y,U=num(al,be); E=np.where(Y<=1,Y*(2*(1+al)-Y)/2,((1+2*al)+(Y-1)*((1+2*al)-Y)/be)/2)
    print(al,be,"max difference from weak-form solution",abs(U-E).max()); assert abs(U-E).max()<1e-8
