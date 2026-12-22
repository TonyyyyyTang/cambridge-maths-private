"""Blind audit check: attractive delta well, psi=sqrt(k)e^{-k|x|}, k=mU/hbar^2, E=-mU^2/2hbar^2."""
import sympy as sp
from scipy.optimize import brentq
import numpy as np
m, U, hb, A, B, k = sp.symbols('m U hbar A B kappa', positive=True); x = sp.symbols('x', real=True)
L, R = A*sp.exp(k*x), B*sp.exp(-k*x)
assert sp.solve(sp.Eq(L.subs(x, 0), R.subs(x, 0)), B) == [A]                 # continuity
R = R.subs(B, A)
jump = R.diff(x).subs(x, 0) - L.diff(x).subs(x, 0)
ks = sp.solve(sp.Eq(jump, -2*m*U/hb**2*A), k)
assert len(ks) == 1 and sp.simplify(ks[0]-m*U/hb**2) == 0                     # unique
k0 = ks[0]; E = sp.simplify(-hb**2*k0**2/(2*m))
assert sp.simplify(E + m*U**2/(2*hb**2)) == 0
for f in (L, R):
    assert sp.simplify((-hb**2/(2*m)*f.diff(x, 2) - E*f).subs(k, k0)) == 0    # TISE x != 0
psi0 = sp.sqrt(m*U)/hb
psi = psi0*sp.exp(-k0*x)
assert sp.simplify(2*sp.integrate(psi**2, (x, 0, sp.oo)) - 1) == 0            # normalised
T = sp.simplify(hb**2/(2*m)*2*sp.integrate(psi.diff(x)**2, (x, 0, sp.oo)))
assert sp.simplify(T - U*psi0**2 - E) == 0                                    # <T>+<V>=E
# independent limit: square well depth U/(2a), width 2a, a->0 (m=hbar=1, U=1.7)
u = 1.7; prev = None
for a in (1e-1, 1e-2, 1e-3, 1e-4):
    V0 = u/(2*a)
    g = lambda e: (lambda q, kk: q*np.tan(q*a)-kk)(np.sqrt(2*(V0+e)), np.sqrt(-2*e))
    e = brentq(g, -min(V0, 5)*(1-1e-12), -1e-9); err = abs(e+u*u/2)
    assert prev is None or err < prev/5
    prev = err
assert prev < 1e-3
# printed remark -U<E: numerically true iff mU<2 hbar^2, so it is not a general property
val = lambda u_: float(E.subs({m: 1, hb: 1, U: u_}))
assert val(1) > -1 and val(3) < -3 and val(2) == -2
print('kappa =', k0, ' E =', E)
print("PASS sheet-2 q02 delta well: unique bound state, energy, normalisation, square-well limit")
