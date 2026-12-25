import sympy as sp, numpy as np
from scipy.integrate import quad, solve_bvp
x,s=sp.symbols('x xi',real=True)
L=lambda y:y.diff(x,2)-y.diff(x)+sp.Rational(5,4)*y
A=-sp.exp((x-s)/2)*sp.sin(x)*sp.cos(s); B=-sp.exp((x-s)/2)*sp.sin(s)*sp.cos(x)
assert sp.simplify(L(A))==0==sp.simplify(L(B))
assert A.subs(x,0)==0 and B.subs(x,sp.pi/2)==0
assert sp.simplify((A-B).subs(x,s))==0 and sp.simplify((B-A).diff(x).subs(x,s))==1
y=sp.exp(x/2)*(1-sp.sin(x)-sp.cos(x))
assert sp.simplify(L(y)-sp.exp(x/2))==0 and y.subs(x,0)==0 and sp.simplify(y.subs(x,sp.pi/2))==0
G=lambda X,S:-np.exp((X-S)/2)*np.sin(min(X,S))*np.cos(max(X,S))
Y=lambda f,X:quad(lambda S:G(X,S)*f(S),0,X)[0]+quad(lambda S:G(X,S)*f(S),X,np.pi/2)[0]
for X in(.3,.9,1.4): assert abs(Y(lambda S:np.exp(S/2),X)-float(y.subs(x,X)))<1e-10
# another forcing against an independent BVP solver
f=lambda S:np.cos(3*S)+S**2
b=solve_bvp(lambda t,z:[z[1],z[1]-1.25*z[0]+f(t)],lambda a,b:[a[0],b[0]],np.linspace(0,np.pi/2,50),np.zeros((2,50)),tol=1e-9)
e=max(abs(b.sol(X)[0]-Y(f,X)) for X in(.3,.9,1.4)); print("BVP difference",e); assert e<1e-7
print("ALL OK")
