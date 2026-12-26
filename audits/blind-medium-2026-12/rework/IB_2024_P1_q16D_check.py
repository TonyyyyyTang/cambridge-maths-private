"""Film on an incline with upslope wind stress: finite-difference solution, force balance and reversal thresholds."""
import numpy as np, sympy as sp
from scipy.optimize import brentq
rho, g, al, h, mu, p0 = 1.2, 9.8, 0.35, 0.6, 0.9, 5.0
G = rho*g*np.sin(al)
def num(tau, n=400):        # finite volumes: d/dy(mu u') + G = 0, u(0)=0, mu u'(h) = -tau
    d = h/n; A = np.zeros((n, n)); b = -G*d*np.ones(n)
    for i in range(n):
        if i: A[i, i-1] += mu/d; A[i, i] -= mu/d
        else: A[i, i] -= 2*mu/d
        if i < n-1: A[i, i+1] += mu/d; A[i, i] -= mu/d
        else: b[i] += tau
    u = np.linalg.solve(A, b); return u[-1]-tau/mu*d/2, 2*mu*u[0]/d, u.sum()*d
uh = lambda t: G*h*h/(2*mu)-t*h/mu
t0 = lambda t: G*h-t
q = lambda t: G*h**3/(3*mu)-t*h*h/(2*mu)
for t in (0, .7, 2.5): 
    s = num(t); print("tau", t, np.round(s, 5), np.round((uh(t), t0(t), q(t)), 5))
    assert np.allclose(s, (uh(t), t0(t), q(t)), atol=2e-2, rtol=5e-3)
th = [brentq(lambda t: num(t)[i], 0, 3*G*h)/(G*h) for i in range(3)]
print("numerical thresholds / (rho g h sin a): surface, bed stress, flux =", np.round(th, 4))
assert np.allclose(th, (1/2, 1, 2/3), atol=6e-3)
y, H, m, r, gg, a, T, P = sp.symbols('y h mu rho g alpha tau p0', positive=True)
u = (r*gg*sp.sin(a)*(H*y-y**2/2)-T*y)/m; p = P+r*gg*sp.cos(a)*(H-y)
assert sp.simplify(m*u.diff(y, 2)+r*gg*sp.sin(a)) == 0 and sp.simplify(p.diff(y)+r*gg*sp.cos(a)) == 0
assert u.subs(y, 0) == 0 and sp.simplify(m*u.diff(y).subs(y, H)+T) == 0 and p.subs(y, H) == P
assert sp.simplify(sp.integrate(u, (y, 0, H))-(r*gg*H**3*sp.sin(a)/(3*m)-T*H**2/(2*m))) == 0
print("momentum equations, boundary conditions and flux (symbolic): OK")
