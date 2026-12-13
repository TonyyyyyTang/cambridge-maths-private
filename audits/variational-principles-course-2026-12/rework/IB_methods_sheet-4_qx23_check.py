"""Blind audit check for IB/methods/sheet-4/qx23 (Claude Opus 5.5 fresh auditor)."""
import sympy as sp
from sympy.calculus.euler import euler_equations

x, y, z, eps0, h = sp.symbols('x y z epsilon0 h', real=True)
psi = sp.Function('psi')(x, y, z)

# 1. Euler-Lagrange equation of F = (eps/2)|grad psi|^2 with constant eps
F = eps0/2*(psi.diff(x)**2 + psi.diff(y)**2 + psi.diff(z)**2)
eq = euler_equations(F, psi, [x, y, z])[0]
lap = psi.diff(x, 2) + psi.diff(y, 2) + psi.diff(z, 2)
print("EL (const eps):", sp.simplify(eq.lhs + eps0*lap) == 0, "-> -eps*Laplacian(psi) = 0")

# 2. Variable eps(x,y,z): EL is div(eps grad psi) = 0
e = sp.Function('e')(x, y, z)
Fv = e/2*(psi.diff(x)**2 + psi.diff(y)**2 + psi.diff(z)**2)
eqv = euler_equations(Fv, psi, [x, y, z])[0]
div = sum((e*psi.diff(v)).diff(v) for v in (x, y, z))
print("EL (variable eps) = -div(eps grad psi):", sp.simplify(eqv.lhs + div) == 0)

# 3. Explicit first variation on the unit cube V=[0,1]^3, eta vanishing on boundary
eta = sp.sin(sp.pi*x)*sp.sin(sp.pi*y)*sp.sin(sp.pi*z)*x
def J(p):
    g = [p.diff(v) for v in (x, y, z)]
    return sp.integrate(sp.Rational(1, 2)*sum(gi**2 for gi in g), (x, 0, 1), (y, 0, 1), (z, 0, 1))
harm = x**2 - y**2 + 3*x*y*z + z   # harmonic
nonharm = x**2 + y**2              # Laplacian = 4
print("Laplacian(harm) =", sp.simplify(sum(harm.diff(v, 2) for v in (x, y, z))))
for name, p in [("harmonic", harm), ("non-harmonic", nonharm)]:
    dJ = sp.simplify(sp.diff(J(p + h*eta), h).subs(h, 0))
    print(f"dJ/dh at h=0 for {name}:", dJ, "=", sp.N(dJ))
# second variation is int |grad eta|^2 > 0 (minimum)
d2 = sp.simplify(sp.diff(J(harm + h*eta), h, 2))
print("second variation (eps=1):", d2, "=", sp.N(d2), "> 0")
# cross-check: for non-harmonic p, dJ = -int eta*Laplacian(p) (boundary term vanishes)
pred = -sp.integrate(eta*4, (x, 0, 1), (y, 0, 1), (z, 0, 1))
print("predicted -int eta*Lap(p) for non-harmonic:", sp.simplify(pred), "=", sp.N(pred))
