import sympy as sp, numpy as np
x=sp.symbols('x',positive=True); n,a,b=sp.symbols('n a b'); y=sp.Function('y')(x)
assert sp.simplify(sp.diff((1-x**2)*y.diff(x),x)+n*(n+1)*y-((1-x**2)*y.diff(x,2)-2*x*y.diff(x)+n*(n+1)*y))==0
mu=x**(b-1)*sp.exp(-x)
assert sp.simplify((sp.diff(x**b*sp.exp(-x)*y.diff(x),x)-a*mu*y-mu*(x*y.diff(x,2)+(b-x)*y.diff(x)-a*y))/mu)==0
k,m=sp.symbols('k m',integer=True,positive=True)
Y=sp.exp(-2*x)*sp.sin(k*sp.pi*x)
assert sp.simplify(Y.diff(x,2)+4*Y.diff(x)+4*Y+k**2*sp.pi**2*Y)==0
for i in range(1,5):
    for j in range(1,5):
        v=sp.integrate(sp.exp(4*x)*(Y.subs(k,i)*Y.subs(k,j)),(x,0,1)); assert sp.simplify(v-(sp.Rational(1,2) if i==j else 0))==0
v=float(sp.integrate(Y.subs(k,1)*Y.subs(k,2),(x,0,1)).evalf()); print("unweighted <y1,y2> =",v); assert abs(v)>1e-3
# spectrum independent of ansatz: finite differences of -(y''+4y'+4y)
N=800;h=1/N;M=np.zeros((N-1,N-1))
for i in range(N-1):
    M[i,i]=2/h**2-4
    if i: M[i,i-1]=-1/h**2+2/h
    if i<N-2: M[i,i+1]=-1/h**2-2/h
e=np.sort(np.linalg.eigvals(M).real)[:4]; print("FD eigenvalues/pi^2:",e/np.pi**2)
assert np.allclose(e/np.pi**2,[1,4,9,16],rtol=2e-3); print("ok")
