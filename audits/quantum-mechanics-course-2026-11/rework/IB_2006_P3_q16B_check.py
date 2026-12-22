"""Checks for IB/2006/P3/q16B (blind audit rework)."""
import numpy as np, sympy as sp
from scipy.integrate import quad

x, t = sp.symbols('x t', real=True)
hb = sp.symbols('hbar', positive=True)
tau = 1 + sp.I*hb*t
psi = (2*sp.pi)**sp.Rational(-1, 4)*tau**sp.Rational(-1, 2)*sp.exp(-x**2/(4*tau))
# solves the free Schrodinger equation with m = 1/2
assert sp.simplify((sp.diff(psi, t) - sp.I*hb*sp.diff(psi, x, 2))/psi) == 0

# quoted integrals, checked numerically at several complex a
for a in (1+0j, 2+3j, 0.7-1.9j, 4+4j):
    c = 2*a.real/abs(a)**2
    I1 = quad(lambda y: y*y*np.exp(-c*y*y), -np.inf, np.inf)[0]
    I2 = quad(lambda y: 4*y*y/abs(a)**2*np.exp(-c*y*y), -np.inf, np.inf)[0]
    assert abs(I1 - .25*np.sqrt(np.pi/2)*abs(a)**3/a.real**1.5) < 1e-7*I1
    assert abs(I2 - np.sqrt(np.pi/2)*abs(a)/a.real**1.5) < 1e-7*I2

# moments directly from psi, with the derivative of psi evaluated independently
def moments(f, df, h):
    q = lambda g: quad(g, -np.inf, np.inf, limit=400)[0]
    n = q(lambda y: abs(f(y))**2)
    mx = q(lambda y: y*abs(f(y))**2)
    x2 = q(lambda y: y*y*abs(f(y))**2)
    mp = q(lambda y: (np.conj(f(y))*(-1j*h)*df(y)).real)
    p2 = q(lambda y: h*h*abs(df(y))**2)
    return n, mx, np.sqrt(x2-mx**2), mp, np.sqrt(p2-mp**2)

dpsi = sp.diff(psi, x)
for h in (0.5, 1.0, 1.7):
    for T in (-1.3, 0.0, 0.4, 2.0):
        f = sp.lambdify(x, psi.subs({hb: h, t: T}), 'numpy')
        df = sp.lambdify(x, dpsi.subs({hb: h, t: T}), 'numpy')
        n, mx, dx, mp, dp = moments(f, df, h)
        s = np.sqrt(1+h*h*T*T)
        assert abs(n-1) < 1e-7 and abs(mx) < 1e-7 and abs(mp) < 1e-7
        assert abs(dx-s) < 1e-6 and abs(dp-h/2) < 1e-6
        assert dx*dp >= h/2-1e-7
        assert (abs(dx*dp-h/2) < 1e-6) == (T == 0.0)

# general inequality on random non-Gaussian states with nonzero <x>, <p>
rng = np.random.default_rng(1)
for _ in range(6):
    c = rng.normal(size=4)+1j*rng.normal(size=4); k, x0 = rng.normal(size=2)
    P = np.polynomial.Polynomial(c); dP = P.deriv()
    E = lambda y: np.exp(-(y-x0)**2/2+1j*k*y)
    g = lambda y: P(y)*E(y); dg = lambda y: (dP(y)+P(y)*(-(y-x0)+1j*k))*E(y)
    N = np.sqrt(quad(lambda y: abs(g(y))**2, -np.inf, np.inf)[0])
    n, mx, dx, mp, dp = moments(lambda y: g(y)/N, lambda y: dg(y)/N, 1.0)
    assert dx*dp >= 0.5-1e-7
print("PASS: quoted integrals, Dx=sqrt(1+hbar^2 t^2), Dp=hbar/2, product >= hbar/2 with equality only at t=0, random states")
