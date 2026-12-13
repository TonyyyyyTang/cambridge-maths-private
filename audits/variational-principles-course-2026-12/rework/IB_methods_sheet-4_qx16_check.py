"""Blind audit check for IB/methods/sheet-4/qx16 (Claude Opus 5.5 fresh auditor)."""
import sympy as sp
import numpy as np
from scipy.optimize import minimize

x1, x2, x3 = sp.symbols('x1 x2 x3', real=True)
X = [x1, x2, x3]
phi = sp.Rational(1, 4)*(x1**4 + x2**4 + x3**4) - x2*x3 - x3*x1 - x1*x2
grad = [sp.diff(phi, v) for v in X]
sols = sp.solve(grad, X, dict=True)
real_sols = [s for s in sols if all(sp.im(sp.N(s[v])) == 0 for v in X)]
print("real stationary points:", real_sols)
assert len(real_sols) == 3
H = sp.hessian(phi, X)
for s in real_sols:
    Hs = H.subs(s)
    ev = Hs.eigenvals()
    print("point", [s[v] for v in X], "phi =", sp.simplify(phi.subs(s)), "Hessian eigenvalues", ev)

# algebraic lower bound: phi + 3 = sum (x_i^2-2)^2/4 + sum_{i<j} (x_i-x_j)^2/2
lhs = phi + 3
rhs = sum((v**2 - 2)**2 for v in X)/4 + ((x1-x2)**2 + (x2-x3)**2 + (x3-x1)**2)/2
print("phi+3 - SOS identity simplifies to:", sp.expand(lhs - rhs))
assert sp.expand(lhs - rhs) == 0

# numerical global minimisation from random starts
rng = np.random.default_rng(20261213)
f = sp.lambdify([X], phi, 'numpy')
g = sp.lambdify([X], grad, 'numpy')
mins = set()
best = np.inf
for _ in range(400):
    r = minimize(lambda z: f(z), rng.normal(scale=3, size=3), jac=lambda z: np.array(g(z), float), method='BFGS')
    best = min(best, r.fun)
    mins.add(tuple(np.round(r.x, 3)))
print("best numerical minimum:", best, " distinct local-minimiser points found:", sorted(mins))

# tangent cone at origin: phi = r^2[(1-S(u)^2)/2 + r^2 sum u_i^4/4]
r = sp.symbols('r', positive=True)
u = sp.symbols('u1:4', real=True)
phir = phi.subs({x1: r*u[0], x2: r*u[1], x3: r*u[2]})
S = sum(u)
target = r**2*((sum(ui**2 for ui in u) - S**2)/2 + r**2*sum(ui**4 for ui in u)/4)
print("polar form check (should be 0):", sp.expand(phir - target))
# cone S^2 = |u|^2 <=> cos^2(theta)=1/3 with axis (1,1,1)/sqrt3
th = sp.atan(sp.sqrt(2))
print("cos^2(atan sqrt2) =", sp.simplify(sp.cos(th)**2))
# numerically: points on phi=0 with small r approach the cone
for rr in [1e-1, 1e-2, 1e-3]:
    # pick direction in plane containing axis, solve for angle with phi(r u)=0
    from scipy.optimize import brentq
    n = np.ones(3)/np.sqrt(3); e = np.array([1, -1, 0])/np.sqrt(2)
    F = lambda t: f(rr*(np.cos(t)*n + np.sin(t)*e))
    t0 = brentq(F, 0.5, 1.2)
    print(f"r={rr}: angle from axis on phi=0 surface = {t0:.8f}, atan(sqrt2) = {np.arctan(np.sqrt(2)):.8f}")
