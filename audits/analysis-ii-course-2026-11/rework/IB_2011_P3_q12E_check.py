import sympy as sp, numpy as np
# counterexample
t,a,b=sp.symbols('t a b',real=True)
F=lambda x,y: x**2*y/(x**4+y**2)
bn=sp.symbols('b',nonzero=True)
q=sp.simplify(F(t*a,t*bn)/t)
assert sp.simplify(sp.limit(q,t,0)-a**2/bn)==0
assert sp.simplify(F(t*a,sp.Integer(0)))==0
assert sp.simplify(F(t,t**2)-sp.Rational(1,2))==0
# derivative of the cube: exact non-commuting expansion and entrywise Jacobian
A,H=sp.symbols('A H',commutative=False)
R=A*H**2+H*A*H+H**2*A+H**3
assert sp.expand((A+H)**3-A**3-(H*A**2+A*H*A+A**2*H)-R)==0
for k in (1,2,3):
    X=sp.Matrix(k,k,sp.symbols('x0:%d'%k**2)); Y=sp.Matrix(k,k,sp.symbols('y0:%d'%k**2))
    s=sp.symbols('s')
    d=((X+s*Y)**3).applyfunc(lambda e: sp.diff(sp.expand(e),s).subs(s,0))
    assert (d-(Y*X**2+X*Y*X+X**2*Y)).applyfunc(sp.expand)==sp.zeros(k)
    J=(X**3).reshape(k*k,1).jacobian(list(X)).subs({X[i,j]:int(i==j) for i in range(k) for j in range(k)})
    assert J==3*sp.eye(k*k)                                   # D_I f = 3 id
# remainder bound, operator norm
rng=np.random.default_rng(0); nm=lambda M: np.linalg.norm(M,2)
for _ in range(300):
    P=rng.normal(size=(4,4)); Q=rng.normal(size=(4,4))*10**rng.uniform(-3,0)
    r=np.linalg.matrix_power(P+Q,3)-P@P@P-(Q@P@P+P@Q@P+P@P@Q)
    assert nm(r)<=3*nm(P)*nm(Q)**2+nm(Q)**3+1e-10
# global uniqueness fails: rotation by 2pi/3 also cubes to I
c,s_=sp.Rational(-1,2),sp.sqrt(3)/2
assert (sp.Matrix([[c,-s_],[s_,c]])**3).applyfunc(sp.simplify)==sp.eye(2)
# Newton with the frozen derivative 3I finds a cube root near I
B=np.eye(3)+0.05*rng.normal(size=(3,3)); Z=np.eye(3)
for _ in range(200): Z=Z-(Z@Z@Z-B)/3
assert nm(Z@Z@Z-B)<1e-12 and nm(Z-np.eye(3))<0.2
print("PASS: counterexample limits, D_A(H), remainder bound, D_I=3 id, local cube root")
