"""Blind audit check for IB/2002/P4/q2A (largest box in ellipsoid)."""
import sympy as sp
import numpy as np
from scipy.optimize import minimize

x, y, z, lam = sp.symbols('x y z lambda', positive=True)
a, b, c = sp.symbols('a b c', positive=True)
V = 8*x*y*z
g = x**2/a**2 + y**2/b**2 + z**2/c**2 - 1
L = V - lam*g
sols = sp.solve([sp.diff(L, v) for v in (x, y, z)] + [g], [x, y, z, lam], dict=True)
print("positive critical points:", sols)
assert len(sols) == 1
s = sols[0]
Vmax = sp.simplify(V.subs(s))
print("Vmax =", Vmax, "=", sp.nsimplify(Vmax))
assert sp.simplify(Vmax - 8*a*b*c/(3*sp.sqrt(3))) == 0
assert sp.simplify(s[lam] - 4*a*b*c/sp.sqrt(3)) == 0
print("lambda =", sp.simplify(s[lam]))

# numerical global check for random semi-axes: parametrise by (x,y) with z from constraint
rng = np.random.default_rng(1)
for _ in range(5):
    A, B, C = rng.uniform(0.5, 3, 3)
    def negvol(p):
        X, Y = p
        r = 1 - X**2/A**2 - Y**2/B**2
        if X <= 0 or Y <= 0 or r <= 0:
            return 0.0
        return -8*X*Y*C*np.sqrt(r)
    best = min((minimize(negvol, rng.uniform(0.1, 0.9, 2)*[A, B], method='Nelder-Mead',
                         options={'xatol': 1e-12, 'fatol': 1e-14}) for _ in range(5)),
               key=lambda r: r.fun)
    exact = 8*A*B*C/(3*np.sqrt(3))
    print(f"a,b,c=({A:.3f},{B:.3f},{C:.3f}) numeric max={-best.fun:.10f} formula={exact:.10f}")
    assert abs(-best.fun - exact) < 1e-7

# rotated boxes: random orthonormal frame, edges scaled to lie on ellipsoid (affine-map argument check)
for _ in range(5):
    A, B, C = rng.uniform(0.5, 3, 3)
    Q, _ = np.linalg.qr(rng.normal(size=(3, 3)))
    h = np.abs(rng.normal(size=3)); h /= np.linalg.norm(h)   # half-edges in sphere, p^2+q^2+r^2=1
    M = np.diag([A, B, C])
    edges = M @ Q @ np.diag(h)              # half-edge vectors of the image parallelepiped
    verts = [edges @ np.array(s) for s in np.array(np.meshgrid([-1,1],[-1,1],[-1,1])).T.reshape(-1,3)]
    on = max(abs(v[0]**2/A**2 + v[1]**2/B**2 + v[2]**2/C**2 - 1) for v in verts)
    vol = 8*abs(np.linalg.det(edges))
    assert on < 1e-12 and vol <= 8*A*B*C/(3*np.sqrt(3)) + 1e-12
print("random parallelepipeds inscribed via affine image of sphere boxes: all vertices on ellipsoid, volume <= bound")
print("ALL CHECKS PASSED")
