"""Audit check for sheet-2 qx17."""
import sympy as sp, cmath, math
from scipy.integrate import quad
t = sp.symbols('t', real=True); E = sp.exp(sp.I*t)
a = sp.integrate(sp.expand(sp.exp(-sp.I*t)*sp.I*E), (t, -sp.pi, sp.pi))
b = sp.simplify(sp.integrate(sp.I*sp.exp(3*sp.I*t/2), (t, -sp.pi, sp.pi)))
c = sp.simplify(sp.integrate(sp.expand((1+sp.exp(-sp.I*t))*sp.I*E), (t, -sp.pi, sp.pi)))
print("exact: zbar (i)", a, "| sqrt (i)", b, "| zbar (ii)", c)
assert a == 2*sp.pi*sp.I and sp.simplify(b + sp.Rational(4, 3)*sp.I) == 0 and c == 2*sp.pi*sp.I
def num(f, cen):
    g = lambda s: f(cen+cmath.exp(1j*s))*1j*cmath.exp(1j*s)   # cmath.sqrt is principal
    return complex(quad(lambda s: g(s).real, -math.pi, math.pi, limit=400)[0], quad(lambda s: g(s).imag, -math.pi, math.pi, limit=400)[0])
for name, f, cen, ex in (("zbar (i)", lambda z: z.conjugate(), 0, 2j*math.pi), ("sqrt (i)", cmath.sqrt, 0, -4j/3),
                         ("zbar (ii)", lambda z: z.conjugate(), 1, 2j*math.pi), ("sqrt (ii)", cmath.sqrt, 1, 0)):
    v = num(f, cen); print(name, "numeric error < 1e-8:", abs(v-ex) < 1e-8); assert abs(v-ex) < 1e-8
