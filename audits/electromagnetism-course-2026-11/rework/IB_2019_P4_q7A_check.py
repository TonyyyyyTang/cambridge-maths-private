import sympy as sp
x, y, z, t = X = sp.symbols('x y z t', real=True)
E0, k, c, m = sp.symbols('E k c mu0', positive=True)
def curl(F): return sp.Matrix([sp.diff(F[2], y)-sp.diff(F[1], z), sp.diff(F[0], z)-sp.diff(F[2], x), sp.diff(F[1], x)-sp.diff(F[0], y)])
def div(F): return sum(sp.diff(F[i], X[i]) for i in range(3))
zero = lambda M: all(sp.simplify(e) == 0 for e in sp.Matrix(M))

# circular solution, both signs of omega
for s in (1, -1):
    w = s*c*k; ph = k*z-w*t
    E = E0*sp.Matrix([sp.cos(ph), -sp.sin(ph), 0]); B = s*E0/c*sp.Matrix([sp.sin(ph), sp.cos(ph), 0])
    cplx = sp.Matrix([1, sp.I, 0])*E0*sp.exp(sp.I*ph); Bc = s*E0/c*sp.Matrix([-sp.I, 1, 0])*sp.exp(sp.I*ph)
    assert zero(cplx.applyfunc(lambda e: sp.re(sp.expand_complex(e)))-E)
    assert zero(Bc.applyfunc(lambda e: sp.re(sp.expand_complex(e)))-B)
    assert sp.simplify(div(E)) == 0 and sp.simplify(div(B)) == 0
    assert zero(curl(E)+B.diff(t)) and zero(curl(B)-E.diff(t)/c**2)
    assert zero(E.cross(B)/m-sp.Matrix([0, 0, s*E0**2/(m*c)]))

# general real k, complex E0 perpendicular to k: algebraic equations
K = sp.Matrix(sp.symbols('k1:4', real=True)); u = sp.Matrix(sp.symbols('u1:4')); 
w = c*sp.sqrt(K.dot(K)); e = K.cross(u); b = K.cross(e)/w       # e is a general vector orthogonal to K
assert sp.simplify(sp.expand(K.dot(e))) == 0 and sp.simplify(sp.expand(K.dot(b))) == 0
assert zero((K.cross(b)+w/c**2*e).applyfunc(sp.expand))
print("PASS IB_2019_P4_q7A: Maxwell satisfied, B=(E/c)(sin,cos,0), S=E^2/(mu0 c) z-hat for omega=ck")
