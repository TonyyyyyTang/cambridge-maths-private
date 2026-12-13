"""Blind audit check for IB/2014/P1/q13B (Claude Opus 5.5 fresh auditor)."""
import sympy as sp
from mpmath import mp, quad, sin, cos, sqrt, pi, mpf

mp.dps = 30
z = sp.symbols('z')
a, b = sp.symbols('a b', positive=True)
k = sp.symbols('k', positive=True)

# Integrand after z = e^{i theta}: (i/(2b)) (z^2-1)^2 / (z^2 (z^2 + 2 k z + 1)), k = a/b
h = (z**2 - 1)**2 / (z**2 * (z**2 + 2*k*z + 1))
alpha = -k + sp.sqrt(k**2 - 1)
r0 = sp.simplify(sp.residue(h, z, 0))
ra = sp.simplify(sp.limit((z - alpha) * h, z, alpha))
print("Res_0 =", r0)
print("Res_alpha =", sp.simplify(ra))
I_sym = sp.simplify(2*sp.pi*sp.I * sp.I/(2*b) * (r0 + ra))
I_sym_ab = sp.simplify(I_sym.subs(k, a/b))
target = 2*sp.pi/b**2 * (a - sp.sqrt(a**2 - b**2))
for kv in [sp.Rational(5, 4), 2, 3, 10]:
    assert abs(sp.N((I_sym - (2*sp.pi/b)*(k - sp.sqrt(k**2-1))).subs(k, kv).subs(b, 1))) < 1e-25
print("symbolic residue result matches (2pi/b)(k - sqrt(k^2-1)) for sample k")

# Check substitution identity for the integrand of the contour form
th = sp.symbols('theta', real=True)
zz = sp.exp(sp.I*th)
lhs = sp.sin(th)**2/(a + b*sp.cos(th))
rhs = (sp.I/(2*b)) * ((zz**2 - 1)**2 / (zz**2 * (zz**2 + 2*(a/b)*zz + 1))) * sp.I*zz  # dz = i z dtheta
diff = sp.simplify(sp.expand_complex((lhs - rhs).subs({a: 3, b: 1, th: sp.Rational(7, 10)})))
print("integrand identity residual at sample point:", sp.N(diff))
assert abs(sp.N(diff)) < 1e-20

# |alpha| < 1 check
for av, bv in [(3, 1), (2, 1.9), (5, 0.1)]:
    al = (-av + (av**2 - bv**2)**0.5)/bv
    assert abs(al) < 1, (av, bv)
print("|alpha|<1 for samples")

# Numerical quadrature of original integral
for av, bv in [(3, 1), (2, mpf('1.9')), (5, mpf('0.1')), (mpf('1.5'), 1)]:
    av = mpf(av); bv = mpf(bv)
    num = quad(lambda t: sin(t)**2/(av + bv*cos(t)), [0, pi, 2*pi])
    exact = 2*pi/bv**2*(av - sqrt(av**2 - bv**2))
    print(f"a={av}, b={bv}: quad={num}, formula={exact}, diff={num-exact}")
    assert abs(num - exact) < mpf('1e-20')

# Second integral
J = quad(lambda x: sqrt(1 - x**2)*x**2/(1 + x**2), [0, 1])
Jexact = pi/4*(3 - 2*sqrt(2))
print("int_0^1 sqrt(1-x^2) x^2/(1+x^2) dx =", J, " pi/4 (3-2sqrt2) =", Jexact, " diff =", J - Jexact)
assert abs(J - Jexact) < mpf('1e-15')
# Intermediate: J = (1/4) int_0^pi sin^2/(3+cos)
Jmid = quad(lambda t: sin(t)**2/(4*(3 + cos(t))), [0, pi])
print("(1/4) int_0^pi sin^2/(3+cos) =", Jmid)
assert abs(Jmid - Jexact) < mpf('1e-20')
# SymPy exact simplification of (1/8) * I(3,1)
val = sp.nsimplify(sp.Rational(1, 8) * target.subs({a: 3, b: 1}))
print("exact value (1/8) I(3,1) =", sp.simplify(val), "=", sp.expand(sp.pi/4*(3 - 2*sp.sqrt(2))))
assert sp.simplify(val - sp.pi/4*(3 - 2*sp.sqrt(2))) == 0
print("ALL CHECKS PASSED")
