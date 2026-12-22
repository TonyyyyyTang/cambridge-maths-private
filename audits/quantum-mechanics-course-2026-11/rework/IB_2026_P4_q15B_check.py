"""Continuity equation, and transmission past the well from a direct solve of the matching conditions."""
import numpy as np, sympy as sp
x, t = sp.symbols('x t', real=True); h, m = sp.symbols('hbar m', positive=True)
u, v, U = [sp.Function(s, real=True)(*a) for s, a in (('u', (x, t)), ('v', (x, t)), ('U', (x,)))]
psi, cc = u + sp.I*v, u - sp.I*v
Hp = lambda g: -h**2/(2*m)*sp.diff(g, x, 2) + U*g
rho_t = (Hp(psi)/(sp.I*h))*cc + psi*(-Hp(cc)/(sp.I*h))     # TDSE and its conjugate
j = -sp.I*h/(2*m)*(cc*sp.diff(psi, x) - psi*sp.diff(cc, x))
assert sp.simplify(sp.expand(rho_t + sp.diff(j, x))) == 0

def T(U0, a, mass, hb):
    k, q = np.sqrt(2*mass*(1.5*U0 - U0))/hb, np.sqrt(2*mass*1.5*U0)/hb
    E, K = np.exp(1j*q*a), np.exp(1j*k*a)
    # unknowns r, A, B, tau: e^{ikx}+r e^{-ikx} | A e^{iqx}+B e^{-iqx} | tau e^{ikx}
    M = np.array([[-1, 1, 1, 0], [k, q, -q, 0], [0, E, 1/E, -K], [0, q*E, -q/E, -k*K]], complex)
    r, A, B, tau = np.linalg.solve(M, np.array([1, k, 0, 0], complex))
    assert abs(abs(r)**2 + abs(tau)**2 - 1) < 1e-10
    return abs(tau)**2
rng = np.random.default_rng(15)
for _ in range(400):
    U0, a, mass, hb = rng.uniform(.1, 5, 4)
    G = a*np.sqrt(3*mass)/hb
    assert abs(T(U0, a, mass, hb) - 1/(1 + np.sin(G*np.sqrt(U0))**2/3)) < 1e-9
a, mass, hb = 1.3, .7, .9
mins = [(2*n + 1)**2*np.pi**2*hb**2/(12*mass*a*a) for n in range(4)]
assert all(abs(T(w, a, mass, hb) - .75) < 1e-10 for w in mins)
g = np.linspace(.01, mins[-1]*1.05, 20001); Tg = np.array([T(w, a, mass, hb) for w in g])
assert Tg.min() >= .75 - 1e-12
loc = g[1:-1][(Tg[1:-1] < Tg[:-2]) & (Tg[1:-1] < Tg[2:])]
assert len(loc) == 4 and np.allclose(loc, mins, atol=2*(g[1] - g[0]))
print("PASS continuity equation; F=1/3, G=a sqrt(3m)/hbar; minima T=3/4 at U0=(2n+1)^2 pi^2 hbar^2/(12 m a^2)")
