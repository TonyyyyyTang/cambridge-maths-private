import sympy as sp
t,s=sp.symbols('t s',positive=True)
A=sp.Matrix([[1,2],[2,1]]); g=sp.Matrix([sp.exp(2*t),-2*t]); y0=sp.Matrix([1,-2])
u=-sp.Rational(2,9)*sp.exp(3*t)-sp.exp(2*t)+sp.Rational(2,3)*t+sp.Rational(2,9)
v=sp.Rational(14,3)*sp.exp(-t)+sp.exp(2*t)/3+2*t-2
y=sp.Matrix([(u+v)/2,(u-v)/2])
assert sp.simplify(y.diff(t)-A*y-g)==sp.zeros(2,1) and sp.simplify(y.subs(t,0)-y0)==sp.zeros(2,1)
L=lambda M:M.applyfunc(lambda f:sp.laplace_transform(sp.expand(f),t,s,noconds=True))
# transform formula, tested on the ODE solution
assert sp.simplify(L(y)-(s*sp.eye(2)-A).inv()*(y0+L(g)))==sp.zeros(2,1)
E=(A*t).exp().applyfunc(sp.expand)
assert sp.simplify(L(E)-(s*sp.eye(2)-A).inv())==sp.zeros(2,2)
# non-diagonalisable example
J=sp.Matrix([[-1,1],[0,-1]]); assert sp.simplify(L((J*t).exp())-(s*sp.eye(2)-J).inv())==sp.zeros(2,2)
for n in range(0,6): print(n,[sp.limit(sp.expand(sp.exp(-n*t)*c),t,sp.oo) for c in y])
print("ok")
