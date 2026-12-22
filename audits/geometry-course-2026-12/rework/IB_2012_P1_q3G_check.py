"""Blind audit checks, IB/2012/P1/q3G."""
import math, random
import sympy as sp
u, v = sp.symbols('u v', real=True); R = sp.symbols('R', positive=True)
def fff(sig):
    a, b = sig.diff(u), sig.diff(v)
    return [sp.simplify(x) for x in (a.dot(a), a.dot(b), b.dot(b))], a.cross(b)
sig = sp.Matrix([R*sp.cos(u), R*sp.sin(u), v])
I, N = fff(sig)
assert I == [R**2, 0, 1]; assert sp.simplify(N.dot(N) - R**2) == 0
print("E,F,G for (R cos u, R sin u, v):", I, " |s_u x s_v|^2 =", sp.simplify(N.dot(N)))
J, M = fff(sp.Matrix([R*sp.cos(u/R), R*sp.sin(u/R), v]))
assert J == [1, 0, 1]
print("E,F,G for (R cos(s/R), R sin(s/R), v):", J)
# explicit continuous inverses on the two charts
random.seed(1)
for _ in range(20000):
    r = random.uniform(.1, 5)
    a = random.uniform(-math.pi + 1e-3, math.pi - 1e-3)
    assert abs(2*math.atan(r*math.sin(a)/(r + r*math.cos(a))) - a) < 1e-8
    b = random.uniform(1e-3, 2*math.pi - 1e-3)
    assert abs(math.pi - 2*math.atan(r*math.sin(b)/(r - r*math.cos(b))) - b) < 1e-8
print("inverse formulae on both charts: ok")
