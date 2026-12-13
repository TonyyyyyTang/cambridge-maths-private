"""Audit check for IB/2026/P3/q4B (Claude Opus 5.5 fresh auditor)."""
import sympy as sp
from sympy.calculus.euler import euler_equations

x, y, eps = sp.symbols('x y epsilon', real=True)
u = sp.Function('u')(x, y)

# 1. EL equation for L = u^2 + u_x u_y via SymPy's euler_equations
L = u**2 + sp.diff(u, x)*sp.diff(u, y)
el = euler_equations(L, u, [x, y])[0]
print("SymPy EL:", el)
assert sp.simplify(el.lhs - (2*u - 2*sp.diff(u, x, y))) == 0
print("=> EL equation: u_xy = u")

# 2. First variation by direct expansion with a test function vanishing on C:
#    I[u+eps*eta] - I[u] = eps*int(2u eta + u_x eta_y + u_y eta_x) + O(eps^2).
#    Check integration by parts numerically for a concrete u and eta = (1-r^2)*g.
r, th = sp.symbols('r theta', nonnegative=True)
uu = sp.exp(x)*sp.cos(y) + x**2*y          # arbitrary smooth u
eta = (1 - x**2 - y**2)*(1 + x + 2*y**2)    # vanishes on C
lhs = 2*uu*eta + sp.diff(uu, x)*sp.diff(eta, y) + sp.diff(uu, y)*sp.diff(eta, x)
rhs = (2*uu - 2*sp.diff(uu, x, y))*eta
from scipy.integrate import dblquad
def disk_int(f):
    g = sp.lambdify((r, th), f.subs({x: r*sp.cos(th), y: r*sp.sin(th)})*r, 'math')
    return dblquad(lambda rr, tt: g(rr, tt), 0, 2*float(sp.pi), 0, 1, epsabs=1e-13, epsrel=1e-13)[0]
a, b = disk_int(lhs), disk_int(rhs)
print("first variation integrand integral:", a, " after IBP:", b)
assert abs(a - b) < 1e-9

# 3. Separable solution examples satisfying u_xy = u (sanity of the PDE)
k = sp.symbols('k', nonzero=True)
w = sp.exp(k*x + y/k)
assert sp.simplify(sp.diff(w, x, y) - w) == 0
print("exp(kx + y/k) solves u_xy = u: OK")

# 4. Boundary data x^y on the unit circle: real-valuedness issue
for t in [sp.pi/2, sp.pi, 3*sp.pi/4, 3*sp.pi/2]:
    xv, yv = sp.cos(t), sp.sin(t)
    print("theta =", t, " x^y =", sp.N(sp.Pow(xv, yv, evaluate=True)) if xv != 0 or yv > 0 else "undefined (0^-1)")
print("ALL CHECKS PASSED")
