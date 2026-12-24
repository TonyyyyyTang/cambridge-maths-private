"""Blind audit check: conventions u = grad(phi); u = psi_y, v = -psi_x."""
import sympy as sp
import numpy as np
from scipy.integrate import solve_ivp

x, y = sp.symbols('x y', real=True)
C = sp.symbols('C', real=True, nonzero=True)
div = lambda u, v: sp.simplify(sp.diff(u, x) + sp.diff(v, y))
curl = lambda u, v: sp.simplify(sp.diff(v, x) - sp.diff(u, y))
from_phi = lambda p: (sp.diff(p, x), sp.diff(p, y))
from_psi = lambda s: (sp.diff(s, y), -sp.diff(s, x))
same = lambda a, b: all(sp.simplify(p - q) == 0 for p, q in zip(a, b))
S, D = C*(x**2 + y**2), C*(x**2 - y**2)

u1a = from_phi(S); assert div(*u1a) == 4*C and curl(*u1a) == 0
print('1a u =', u1a, 'div =', div(*u1a))
u1b = from_phi(D); assert div(*u1b) == 0
assert same(from_psi(2*C*x*y), u1b)
print('1b u =', u1b, 'div = 0, psi = 2Cxy')
u2a = from_psi(S); assert div(*u2a) == 0 and curl(*u2a) == -4*C
print('2a u =', u2a, 'curl =', curl(*u2a))
u2b = from_psi(D); assert curl(*u2b) == 0
assert same(from_phi(-2*C*x*y), u2b)
print('2b u =', u2b, 'curl = 0, phi = -2Cxy')

# circulation round r = R in 2a, by direct line integral
t, R = sp.symbols('t R', positive=True)
g = {x: R*sp.cos(t), y: R*sp.sin(t)}
circ = sp.integrate(sp.simplify(u2a[0].subs(g)*sp.diff(g[x], t) + u2a[1].subs(g)*sp.diff(g[y], t)), (t, 0, 2*sp.pi))
assert sp.simplify(circ + 4*C*sp.pi*R**2) == 0
# outflux through r = R in 1a
flux = sp.integrate(sp.simplify(u1a[0].subs(g)*sp.cos(t) + u1a[1].subs(g)*sp.sin(t))*R, (t, 0, 2*sp.pi))
assert sp.simplify(flux - 4*C*sp.pi*R**2) == 0
print('2a circulation =', sp.simplify(circ), '; 1a outflux =', sp.simplify(flux))

# integrate particle paths (C=1): claimed streamline invariants are conserved
cases = {'1a': (u1a, sp.atan2(y, x)), '1b': (u1b, x*y), '2a': (u2a, x**2 + y**2), '2b': (u2b, x**2 - y**2)}
for k, (u, inv) in cases.items():
    f = sp.lambdify((x, y), [c.subs(C, 1) for c in u]); I = sp.lambdify((x, y), inv, 'numpy')
    s = solve_ivp(lambda _, z: f(*z), (0, 0.8), [1.0, 0.4], rtol=1e-11, atol=1e-12)
    drift = np.ptp(I(*s.y)); assert drift < 1e-7
    print(k, 'streamline invariant', inv, 'drift %.1e' % drift, 'end', s.y[:, -1])
# orthogonality of the two families
for u, st in ((u1a, y/x), (u1b, x*y), (u2b, x**2 - y**2)):
    assert sp.simplify(u[0]*sp.diff(st, x) + u[1]*sp.diff(st, y)) == 0
print('ALL OK')
