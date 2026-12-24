"""Blind audit checks: pure straining flow u = alpha x, v = -alpha y."""
import numpy as np
import sympy as sp
from scipy.integrate import solve_ivp

x, y, X, Y, th = sp.symbols('x y X Y theta', real=True)
al, a, t = sp.symbols('alpha a t', positive=True)
u, v = al*x, -al*y
assert sp.simplify(u*sp.diff(x*y, x) + v*sp.diff(x*y, y)) == 0
psi = al*x*y
assert sp.diff(psi, y) == u and -sp.diff(psi, x) == v
print("streamlines: u.grad(xy) = 0, psi = alpha x y: ok")

xt, yt = X*sp.exp(al*t), Y*sp.exp(-al*t)
assert sp.simplify(sp.diff(xt, t) - al*xt) == 0 and sp.simplify(sp.diff(yt, t) + al*yt) == 0
F = x**2*sp.exp(-2*al*t) + y**2*sp.exp(2*al*t)
assert sp.simplify(F.subs({x: xt, y: yt}, simultaneous=True) - X**2 - Y**2) == 0
assert sp.simplify(sp.diff(F, t) + u*sp.diff(F, x) + v*sp.diff(F, y)) == 0
print("material curve: DF/Dt = 0 and F = X^2 + Y^2: ok")

xc, yc = a*sp.cos(th)*sp.exp(al*t), a*sp.sin(th)*sp.exp(-al*t)
area = sp.simplify(sp.integrate(sp.simplify(xc*sp.diff(yc, th) - yc*sp.diff(xc, th)), (th, 0, 2*sp.pi))/2)
assert sp.simplify(area - sp.pi*a**2) == 0 and sp.diff(u, x) + sp.diff(v, y) == 0
print("area =", area, "; div u = 0: ok")

A0, a0, T, N = 0.7, 1.3, 1.5, 400
s = np.linspace(0, 2*np.pi, N, endpoint=False)
z0 = np.r_[a0*np.cos(s), a0*np.sin(s)]
z = solve_ivp(lambda _, q: np.r_[A0*q[:N], -A0*q[N:]], (0, T), z0, rtol=1e-11, atol=1e-12).y[:, -1]
px, py = z[:N], z[N:]
r1 = np.abs(px**2*np.exp(-2*A0*T) + py**2*np.exp(2*A0*T) - a0**2).max()
poly = lambda p, q: 0.5*abs(np.dot(p, np.roll(q, -1)) - np.dot(q, np.roll(p, -1)))
r2 = abs(poly(px, py) - poly(z0[:N], z0[N:]))
assert r1 < 1e-7 and r2 < 1e-7
print(f"numerical advection: curve residual {r1:.1e}, area change {r2:.1e}: ok")
