"""Units hbar = m = a = 1 for numerics: H = -1/2 d^2/dx^2 + V, R^2 = 2 V0."""
import numpy as np, sympy as sp
from scipy.integrate import quad
from scipy.optimize import brentq
from scipy.linalg import eigh_tridiagonal

# symbolic: norm integral N and first moment M with c = -k cot(ka)
k, a, x, u = sp.symbols('k a x u', positive=True)
c = sp.symbols('c', positive=True)
Nin = sp.integrate(sp.sin(k*x)**2, (x, 0, a))
Nout = sp.sin(k*a)**2*sp.integrate(sp.exp(-2*c*u), (u, 0, sp.oo))
Min = sp.integrate(x*sp.sin(k*x)**2, (x, 0, a))
Mout = sp.sin(k*a)**2*sp.integrate((a+u)*sp.exp(-2*c*u), (u, 0, sp.oo))
T = sp.tan(k*a)
sub = {c: -k/T}
claim = (k*a - T)/(2*k)
for expr in (Nin+Nout-claim, Min+Mout-claim**2):
    e = expr.subs(sub).rewrite(sp.exp)
    assert sp.simplify(e) == 0 or all(abs(sp.N(expr.subs(sub).subs({k: kk, a: aa}), 30)) < 1e-25
        for kk, aa in ((sp.Rational(2), 1), (sp.Rational(7, 3), sp.Rational(6, 5)), (5, 1)))

def levels(R):
    out, n = [], 1
    while (n-.5)*np.pi < R:
        lo, hi = (n-.5)*np.pi, min(n*np.pi, R)
        f = lambda y: np.sqrt(max(R*R-y*y, 0))*np.sin(y) + y*np.cos(y)
        out.append(brentq(f, lo, hi)); n += 1
    return out

assert levels(1.5707) == [] and len(levels(1.5709)) == 1

# independent finite-difference spectrum
for R in (2.0, 3.0, 5.5, 9.0):
    L, h = 25., 0.002
    X = np.arange(1, int(L/h))*h
    V = np.where(X < 1-h/4, 0., R*R/2); V[abs(X-1) < h/4] = R*R/4
    w = eigh_tridiagonal(1/h**2+V, -.5/h**2*np.ones(len(X)-1), eigvals_only=True,
                         select='v', select_range=(0, R*R/2*0.99999))
    ys = np.array(levels(R))
    assert len(w) == len(ys) and np.allclose(w, ys**2/2, rtol=2e-3), (R, w, ys**2/2)

# normalised function, <x>, and criterion <x> > a <=> ca < 1
for R in (1.6, 1.8, 2.2, 2.3, 3., 4.75, 5.0, 5.2, 9.):
    ys = levels(R)
    for j, y in enumerate(ys):
        cc = np.sqrt(R*R-y*y); A2 = 2*cc/(1+cc)
        assert abs(A2 - 2*y/(y-np.tan(y))) < 1e-8*(1+A2)
        g = lambda t: A2*np.sin(y)**2*np.exp(-2*cc*(t-1)); end = 1+60/cc
        nrm = quad(lambda t: A2*np.sin(y*t)**2, 0, 1)[0] + quad(g, 1, end, limit=500)[0]
        ex = quad(lambda t: t*A2*np.sin(y*t)**2, 0, 1)[0] + quad(lambda t: t*g(t), 1, end, limit=500)[0]
        assert abs(nrm-1) < 1e-7 and abs(ex-(y-np.tan(y))/(2*y)) < 1e-6
        assert (ex > 1) == (cc < 1)
        if ex > 1: assert j == len(ys)-1          # only the highest level
# thresholds
for n in (1, 2, 3):
    yn = brentq(lambda y: np.sin(y)+y*np.cos(y), (n-.5)*np.pi, n*np.pi)
    Rn = np.sqrt(1+yn*yn); assert Rn < (n+.5)*np.pi
    for R, big in ((Rn-1e-3, True), (Rn+1e-3, False)):
        y = levels(R)[n-1]; assert ((y-np.tan(y))/(2*y) > 1) == big
    print(f"n={n}: y_n={yn:.5f}, <x>>a for {(n-.5)*np.pi:.5f} < R < {Rn:.5f}, V0/Vmin up to {(2*Rn/np.pi)**2:.4f}")
print("PASS IB_2010_P2_q17D")
