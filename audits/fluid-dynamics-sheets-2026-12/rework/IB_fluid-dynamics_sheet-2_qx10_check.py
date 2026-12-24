"""Blind audit check: source in a uniform stream (sheet 2, original question 10)."""
import sympy as sp
import numpy as np
from scipy.integrate import solve_ivp

x, y = sp.symbols('x y', real=True)
U, a, q, r, s = sp.symbols('U a q r s', positive=True)
th = sp.symbols('theta', real=True)

phi = U*x + q/(2*sp.pi)*sp.log(sp.sqrt(x**2 + y**2))
u, v = sp.diff(phi, x), sp.diff(phi, y)
assert sp.simplify(sp.diff(u, x) + sp.diff(v, y)) == 0
flux = sp.integrate(sp.simplify((u*x + v*y).subs({x: r*sp.cos(th), y: r*sp.sin(th)}, simultaneous=True)), (th, 0, 2*sp.pi))
assert sp.simplify(flux - q) == 0
print('phi harmonic off origin; flux out of circle =', sp.simplify(flux))

ua, va = [sp.simplify(e.subs(q, 2*sp.pi*U*a)) for e in (u, v)]
sol = sp.solve([sp.numer(sp.together(ua)), sp.numer(sp.together(va))], [x, y], dict=True)
sol = [z for z in sol if not (z.get(x) == 0 and z.get(y) == 0)]
print('stagnation points:', sol)
assert sol == [{x: -a, y: 0}]

# psi = U r sin(theta) + U a theta in polars: u_r = psi_theta/r, u_theta = -psi_r
psi = U*r*sp.sin(th) + U*a*th
ph = U*r*sp.cos(th) + U*a*sp.log(r)
assert sp.simplify(sp.diff(ph, r) - sp.diff(psi, th)/r) == 0
assert sp.simplify(sp.diff(ph, th)/r + sp.diff(psi, r)) == 0
print('streamfunction: ok')

# dividing streamline y = a(pi-theta); s = pi-theta: (x,y) = (-a s cot s, a s)
X, Yb = -a*s*sp.cot(s), a*s
R = a*s/sp.sin(s)
assert sp.simplify(psi.subs({r: R, th: sp.pi - s}) - sp.pi*U*a) == 0
assert sp.limit(X, s, 0) == -a
print('x near nose:', sp.series(X, s, 0, 4))
assert sp.limit(X.subs(a, 1), s, sp.pi, '-') == sp.oo
print('half-width limit:', sp.limit(Yb, s, sp.pi), '-> width 2 pi a')
S = np.linspace(1e-3, np.pi-1e-3, 5000)
assert (np.diff(-S/np.tan(S)) > 0).all()
print('x strictly increasing along the upper half of the body: ok')

# no flow through the body, numerically, and streamlines integrated from the ODE (U=a=1)
Xn, Yn = -S/np.tan(S), S
uu, vv = 1 + Xn/(Xn**2+Yn**2), Yn/(Xn**2+Yn**2)
dX, dY = np.sin(S)**-2*S - 1/np.tan(S), np.ones_like(S)
assert abs((uu*dY - vv*dX)/np.hypot(dX, dY)).max() < 1e-9
print('u.n = 0 on the body: ok')
f = lambda _, z: [1 + z[0]/(z[0]**2+z[1]**2), z[1]/(z[0]**2+z[1]**2)]
for z0, inside in (((-10, 0.2), False), ((-10, 1.0), False), ((0.01*np.cos(2), 0.01*np.sin(2)), True), ((0.01*np.cos(3), 0.01*np.sin(3)), True)):
    P = lambda z: z[1] + np.arctan2(z[1], z[0])
    o = solve_ivp(f, (0, 400), z0, rtol=1e-10, atol=1e-12)
    yf = o.y[1, -1]
    assert abs(P(o.y[:, -1]) - P(z0)) < 1e-6
    assert (yf < np.pi) == inside
    print(f'start {np.round(z0,4)}: psi/Ua={P(z0):.4f}, final y={yf:.4f}, inside body={inside}')
print('ALL CHECKS PASSED')
