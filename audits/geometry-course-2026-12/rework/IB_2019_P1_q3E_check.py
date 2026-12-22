"""Blind audit check, IB/2019/P1/q3E: disc isometry, radial distance, distance formula."""
import numpy as np, sympy as sp
from scipy.integrate import quad
from scipy.optimize import minimize
a, ab, z, zb = sp.symbols('a abar z zbar')   # conjugates treated as independent symbols
T = (z - a)/(1 - ab*z); Tb = (zb - ab)/(1 - a*zb)
assert sp.simplify(sp.diff(T, z)*sp.diff(Tb, zb)/(1 - T*Tb)**2 - 1/(1 - z*zb)**2) == 0
print("T_a pulls 4|dz|^2/(1-|z|^2)^2 back to itself: ok")
s = sp.symbols('s', positive=True)
assert sp.simplify(sp.diff(2*sp.atanh(s), s) - 2/(1 - s**2)) == 0
print("radial length 2 artanh r: ok")
d = lambda p, q: 2*np.arctanh(abs((p - q)/(1 - np.conj(p)*q)))
rng = np.random.default_rng(1)
pt = lambda: 0.95*np.sqrt(rng.random())*np.exp(2j*np.pi*rng.random())
for _ in range(2000):
    p, q, w = pt(), pt(), pt()
    cosh = 1 + 2*abs(p-q)**2/((1-abs(p)**2)*(1-abs(q)**2))
    assert abs(np.cosh(d(p, q)) - cosh) < 1e-8*cosh
    assert d(p, w) <= d(p, q) + d(q, w) + 1e-9
print("cosh form and triangle inequality on 2000 random triples: ok")
for p, q in [(0.3+0.2j, -0.5+0.6j), (0.7j, 0.1-0.8j), (-0.6, 0.5+0.5j)]:
    w = (q - p)/(1 - np.conj(p)*q)                 # geodesic = image of the radius [0,w]
    g = lambda u: (u*w + p)/(1 + np.conj(p)*u*w)
    dg = lambda u: w*(1 - abs(p)**2)/(1 + np.conj(p)*u*w)**2
    L = quad(lambda u: 2*abs(dg(u))/(1 - abs(g(u))**2), 0, 1)[0]
    assert abs(L - d(p, q)) < 1e-9
    # direct minimisation over polygonal paths, no isometries used
    n = 24; t = np.linspace(0, 1, n+1)[1:-1]; m = (np.arange(8)+.5)/8
    def length(v):
        P = np.r_[p, v[:n-1] + 1j*v[n-1:], q]; e = np.diff(P)
        S = P[:-1, None] + e[:, None]*m
        r = abs(S)**2
        return 1e6 if r.max() >= 1 else (2*abs(e)[:, None]/(1-r)).mean(1).sum()
    v0 = p + t*(q - p)
    M = minimize(length, np.r_[v0.real, v0.imag], method='L-BFGS-B', options={'maxiter': 3000, 'maxfun': 10**6}).fun
    print(f"p={p}, q={q}: formula {d(p,q):.6f}, geodesic integral {L:.6f}, minimised polygon {M:.6f}")
    assert -2e-3 < M - d(p, q) < 2e-2
print("ALL OK")
