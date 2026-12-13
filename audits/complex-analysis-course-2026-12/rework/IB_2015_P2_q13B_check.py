"""Blind audit check for IB/2015/P2/q13B (Claude Opus 5.5 auditor)."""
import sympy as sp
from mpmath import mp, quad, log, pi, inf, mpf
mp.dps = 30
z, x, a = sp.symbols('z x a')

# (i) residue formula sanity: f = g/(z-1)^3 with g = e^z; Res = g''(1)/2! = e/2
f = sp.exp(z)/(z-1)**3
m = 3
res_formula = sp.limit(sp.diff((z-1)**m*f, z, m-1)/sp.factorial(m-1), z, 1)
print("(i) formula:", res_formula, " sympy residue:", sp.residue(f, z, 1))
assert sp.simplify(res_formula - sp.residue(f, z, 1)) == 0

# (ii) residue at z=i of (Log z)^2/(1+z^2)^2, Log principal on branch arg in (-pi/2,3pi/2): Log i = i pi/2
L = sp.Symbol('L')
g = (sp.log(z))**2/(z+sp.I)**2
R = sp.simplify(sp.diff(g, z).subs(z, sp.I))
print("Res at i:", sp.expand(R))
assert sp.simplify(R - (-sp.pi/4 + sp.I*sp.pi**2/16)) == 0
lhs_val = sp.expand(2*sp.pi*sp.I*R)
print("2 pi i Res:", lhs_val)
Ls = sp.pi/4  # int_0^oo dx/(1+x^2)^2
assert sp.simplify(sp.integrate(1/(1+x**2)**2, (x, 0, sp.oo)) - Ls) == 0
I_val = (sp.re(lhs_val) + sp.pi**2*Ls)/2
K_val = sp.im(lhs_val)/(2*sp.pi)
print("I =", sp.simplify(I_val), " K =", sp.simplify(K_val))
assert sp.simplify(I_val - sp.pi**3/16) == 0 and sp.simplify(K_val + sp.pi/4) == 0

# numerical
In = quad(lambda t: log(t)**2/(1+t**2)**2, [0, 1, inf])
Kn = quad(lambda t: log(t)/(1+t**2)**2, [0, 1, inf])
print("numeric I =", In, " pi^3/16 =", pi**3/16)
print("numeric K =", Kn, " -pi/4 =", -pi/4)
assert abs(In - pi**3/16) < mpf('1e-20') and abs(Kn + pi/4) < mpf('1e-20')

# independent: Mellin form J(a)=pi(1-a)/(4cos(pi a/2)); I=J''(0)
J = sp.pi*(1-a)/(4*sp.cos(sp.pi*a/2))
print("J''(0) =", sp.simplify(sp.diff(J, a, 2).subs(a, 0)))
assert sp.simplify(sp.diff(J, a, 2).subs(a, 0) - sp.pi**3/16) == 0
print("ALL CHECKS PASSED")
