import sympy as sp
x,y,z,t=sp.symbols('x y z t',real=True); X=(x,y,z)
E0,k,c=sp.symbols('E0 k c',positive=True)
def curl(F): return sp.Matrix([F[2].diff(y)-F[1].diff(z),F[0].diff(z)-F[2].diff(x),F[1].diff(x)-F[0].diff(y)])
def div(F): return sum(F[i].diff(X[i]) for i in range(3))
Z=sp.zeros(3,1); u=k*(z-c*t)
E=sp.Matrix([E0*sp.sin(u),0,0]); B=sp.Matrix([0,E0/c*sp.sin(u),0]); A=sp.Matrix([-E0/(k*c)*sp.cos(u),0,0])
assert div(E)==0 and div(B)==0 and div(A)==0
assert sp.simplify(curl(E)+B.diff(t))==Z and sp.simplify(curl(B)-E.diff(t)/c**2)==Z
assert sp.simplify(-A.diff(t)-E)==Z and sp.simplify(curl(A)-B)==Z
assert sp.simplify(B-sp.Matrix([0,0,1]).cross(E)/c)==Z
assert sp.simplify(E.diff(z,2)-E.diff(t,2)/c**2)==Z
assert sp.simplify(A.diff(t)-E)!=Z      # opposite sign of A is wrong
print("PASS: Maxwell equations, B=(0,(E0/c) sin k(z-ct),0), A=(-(E0/(kc)) cos k(z-ct),0,0)")
