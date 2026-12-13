"""Blind audit checks for IB/2001/P4/q13B (Claude Opus 5.5 fresh auditor)."""
import cmath
import sympy as sp

z, w, a, b = sp.symbols('z w a b')

# 1. Laurent-series classification of standard examples.
def principal_part_terms(expr, n=8):
    s = sp.series(expr, z, 0, n).removeO()
    return [t for t in sp.Add.make_args(sp.expand(s)) if sp.degree(sp.together(t).as_numer_denom()[1], z) > 0]

assert principal_part_terms(sp.sin(z)/z) == []           # removable
assert sp.simplify(sp.residue(1/z**2, z, 0)) == 0
pp = principal_part_terms(sp.cos(z)/z**3)
print("principal part of cos z / z^3:", sp.Add(*pp))        # finitely many -> pole of order 3
assert sp.Add(*pp) - (1/z**3 - 1/(2*z)) == 0

# exp(1/z): coefficient of z^{-n} is 1/n!, nonzero for all n -> essential
for n in range(1, 8):
    coeff = sp.series(sp.exp(w), w, 0, n + 1).removeO().coeff(w, n)
    assert coeff == sp.Rational(1, sp.factorial(n))
print("exp(1/z) has a_{-n} = 1/n! != 0 for n = 1..7")

# 2. Casorati-Weierstrass illustrated for exp(1/z): z_n = 1/(Log w + 2 pi i n) -> 0, f(z_n) = w.
for target in [2.0 + 0j, -1 + 3j, 1e-3j]:
    zs = [1/(cmath.log(target) + 2j*cmath.pi*n) for n in (10, 100, 1000)]
    errs = [abs(cmath.exp(1/zz) - target) for zz in zs]
    print("w =", target, "|z_n| =", [f"{abs(zz):.2e}" for zz in zs], "max|f(z_n)-w| =", f"{max(errs):.1e}")
    assert max(errs) < 1e-9 and abs(zs[-1]) < 1e-3

# 3. g(1/z) for a polynomial g of degree N has principal part of length exactly N (pole of order N).
for N in range(1, 5):
    coeffs = sp.symbols(f'c0:{N+1}')
    g = sum(c*w**k for k, c in enumerate(coeffs))
    f = sp.expand(g.subs(w, 1/z))
    lowest = min(sp.Poly(sp.expand(f*z**N), z).monoms())[0] - N
    assert lowest == -N
print("g polynomial of degree N  =>  g(1/z) has a pole of order N at 0 (N = 1..4)")

# 4. A polynomial of degree >= 2 has g' with a root, hence (by hint) is not injective;
#    explicit non-injectivity check for z^2 + z and z^3.
assert (lambda g: g(1) == g(-2))(lambda t: t**2 + t)
assert (lambda g: abs(g(1) - g(cmath.exp(2j*cmath.pi/3))) < 1e-12)(lambda t: t**3)
# Degree-1 g = a z + b with a != 0 is injective: a z1 + b = a z2 + b => z1 = z2.
z1, z2 = sp.symbols('z1 z2')
assert sp.solve(sp.Eq(a*z1 + b, a*z2 + b).subs(a, 3), z1) == [z2]
print("all checks passed")
