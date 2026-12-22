"""Blind audit check, IB 2018 P1 q15B (hbar=m=1 in numerics)."""
import sympy as sp, numpy as np
from scipy.optimize import brentq
from scipy.linalg import eigh_tridiagonal
r, k, kap, a, A = sp.symbols('r k kappa a A', positive=True)
lap = lambda f: sp.diff(r*f, r, 2)/r
assert sp.simplify(lap(sp.sin(k*r)/r)+k**2*sp.sin(k*r)/r) == 0
assert sp.simplify(lap(sp.exp(-kap*r)/r)-kap**2*sp.exp(-kap*r)/r) == 0
assert sp.limit(sp.sin(k*r)/r, r, 0) == k
def solve(z0):           # a=1, z0^2 = 2U; all roots of xi cot xi = -sqrt(z0^2-xi^2)
    out = []; n = 0
    while (n+0.5)*np.pi < z0:
        lo, hi = (n+0.5)*np.pi, min((n+1)*np.pi, z0)
        g = lambda t: t*np.cos(t)+np.sqrt(max(z0**2-t*t, 0))*np.sin(t)
        out.append(brentq(g, lo, hi, xtol=1e-14)); n += 1
    return out
def fd(z0, L=30.0, N=60000):   # finite-difference lowest eigenvalues of -chi''/2 + V chi
    h = L/N; x = h*np.arange(1, N)
    V = np.where(x < 1-1e-9, -z0**2/2, 0.0); V[np.abs(x-1) < 1e-9] = -z0**2/4
    return eigh_tridiagonal(1/h**2+V, -0.5/h**2*np.ones(N-2), select='i', select_range=(0, 2))[0]
for z0 in (2.0, 3.0, 5.5):
    xs = solve(z0); E = [-(z0**2-t*t)/2 for t in xs]; F = fd(z0)
    print("z0 =", z0, " E =", np.round(E, 6), " finite diff =", np.round(F[F < 0], 6))
    assert len(E) == (F < 0).sum() and np.allclose(E, F[:len(E)], atol=2e-4)
    for t in xs:       # normalisation constant A^2 = kappa/(2 pi (1+kappa a))
        K = np.sqrt(z0**2-t*t); A2 = K/(2*np.pi*(1+K))
        y = np.linspace(0, 1, 20001); s = np.sin(t*y)**2
        inside = ((s[1:]+s[:-1])/2).sum()*(y[1]-y[0])
        assert abs(4*np.pi*A2*(inside+np.sin(t)**2/(2*K))-1) < 1e-7
# threshold z0 = pi/2
assert solve(np.pi/2*0.999) == [] and len(solve(np.pi/2*1.001)) == 1
assert fd(np.pi/2*0.97)[0] > 0
# large box needed near threshold: kappa ~ (z0^2-(pi/2)^2)/2
assert fd(np.pi/2*1.1, L=60.0)[0] < 0
print("PASS: k cot(ka) = -kappa; bound state iff sqrt(2mU)a/hbar > pi/2, i.e. U > pi^2 hbar^2/(8 m a^2)")
