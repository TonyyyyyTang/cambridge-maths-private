import sympy as sp, numpy as np
x,t=sp.symbols('x t',nonnegative=True)
T=lambda f:sp.integrate(f.subs(x,t),(t,0,x))
one=sp.Integer(1)
assert T(one).subs(x,1)==1                 # ||T1-T0||=||1-0||
assert T(T(one))==x**2/2
for f in (sp.cos(5*x),x**3-x,sp.exp(-x)*sp.sin(7*x)):
    a=T(T(f)); b=sp.integrate((x-t)*f.subs(x,t),(t,0,x))
    assert all(abs(sp.N((a-b).subs(x,v)))<1e-12 for v in (.1,.5,.9,1))
rng=np.random.default_rng(0);X=np.linspace(0,1,2001);m=0
for _ in range(300):
    p=np.polynomial.Polynomial(rng.normal(size=9))
    m=max(m,abs(p.integ().integ()(X)).max()/abs(p(X)).max())
print("max ratio |T^2f|/|f| over random polys:",m);assert m<=.5+1e-9
# iterates: phi with phi^2 contraction but phi not (affine map of R^2)
A=np.array([[0,3.],[.1,0]]);b=np.array([1.,2.]);y=np.linalg.solve(np.eye(2)-A,b)
z=np.array([50.,-70.]);assert np.linalg.norm(A,2)>1>np.linalg.norm(A@A,2)
for _ in range(200): z=A@z+b
assert np.allclose(z,y);print("OK")
