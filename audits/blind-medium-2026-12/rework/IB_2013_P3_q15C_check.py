import sympy as sp
r,t=sp.symbols('r theta',positive=True); n=sp.symbols('n',positive=True,integer=True); A=sp.Symbol('A')
lap=lambda u: sp.diff(r*sp.diff(u,r),r)/r+sp.diff(u,t,2)/r**2
u0=sp.log(r)/sp.log(2); un=A*(r**n+2**n*r**-n)/(1+2**n)*sp.sin(n*t)
assert sp.simplify(lap(u0))==0 and sp.simplify(lap(un))==0
assert u0.subs(r,1)==0 and sp.simplify(u0.subs(r,2)-1)==0
for R in (1,2): assert sp.simplify(un.subs(r,R)-A*sp.sin(n*t))==0
# independent finite-difference radial solve for each mode, not using the formula
import numpy as np
for N in (0,1,3,6):
    M=2000; x=np.linspace(1,2,M+1); h=x[1]-x[0]; a=np.zeros((M+1,M+1)); b=np.zeros(M+1)
    i=np.arange(1,M); a[i,i-1]=1/h**2-1/(2*h*x[i]); a[i,i+1]=1/h**2+1/(2*h*x[i]); a[i,i]=-2/h**2-N**2/x[i]**2
    a[0,0]=a[M,M]=1; b[0]=0 if N==0 else 1; b[M]=1
    ex=np.log(x)/np.log(2) if N==0 else (x**N+2.**N*x**-N)/(1+2.**N)
    assert abs(np.linalg.solve(a,b)-ex).max()<1e-5
print("all checks passed")
