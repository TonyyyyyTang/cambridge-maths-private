"""Minimise the discretised travel time directly (no Euler-Lagrange) and compare with the parabola;
shoot rays with Snell's law and test the apex relation."""
import numpy as np, sympy as sp
from scipy.optimize import minimize
from scipy.integrate import solve_ivp
X, k, y0 = sp.symbols('x k y_0', positive=True)
Y = y0-k*X**2/(4*(1-k*y0))
f = sp.Function('f'); yy, p = sp.symbols('yy p')
F = sp.sqrt(1-k*yy)*sp.sqrt(1+p**2)
g = f(X)
EL = sp.diff(sp.diff(F, p).subs({yy: g, p: g.diff(X)}), X)-sp.diff(F, yy).subs({yy: g, p: g.diff(X)})
r = EL.subs(g, Y).doit()
for v in [(0.3, 0.7, 0.4), (1.1, 0.9, 0.2), (0.05, 0.5, 1.5)]:
    assert abs(float(r.subs({X: v[0], k: v[1], y0: v[2]}))) < 1e-12
print("Euler-Lagrange residual of parabola: 0 at sample points")
K, x0, N = 1.0, 0.5, 80
xs = np.linspace(-x0, x0, N+1); h = xs[1]-xs[0]
def T(v):
    y = np.concatenate([[0], v, [0]]); m = (y[1:]+y[:-1])/2
    return np.sum(np.sqrt(1-K*m)*np.hypot(h, np.diff(y)))
s = minimize(T, np.zeros(N-1), method='BFGS', options={'gtol': 1e-9, 'maxiter': 2000})
Y0 = (1-np.sqrt(1-(K*x0)**2))/(2*K)
ex = Y0-K*xs[1:-1]**2/(4*(1-K*Y0))
print("direct minimisation: apex", s.x.max(), "formula", Y0, "max path error", abs(s.x-ex).max())
assert abs(s.x-ex).max() < 1e-4
# shooting: ray equations in arclength-like form, launch angle a
for kk, a in [(0.8, 0.3), (0.8, 0.9), (1.5, 1.2)]:
    # x'=cos t, y'=sin t, dt/ds = -(k/(2(1-ky))) cos t  (from d/ds(n T)=grad n, n=sqrt(1-ky))
    rhs = lambda s, z: [np.cos(z[2]), np.sin(z[2]), -kk/(2*(1-kk*z[1]))*np.cos(z[2])]
    ap = lambda s, z: z[2]
    en = lambda s, z: z[1] if s > 1e-6 else 1
    en.terminal = True; en.direction = -1
    q = solve_ivp(rhs, [0, 50], [0, 0, a], events=[ap, en], rtol=1e-11, atol=1e-12)
    top = q.y_events[0][0][1]; half = q.y_events[1][0][0]/2
    print("ray k=%g angle=%g: (k x0)^2=%.9f  4ky0(1-ky0)=%.9f" % (kk, a, (kk*half)**2, 4*kk*top*(1-kk*top)))
    assert abs((kk*half)**2-4*kk*top*(1-kk*top)) < 1e-7
print("OK")
