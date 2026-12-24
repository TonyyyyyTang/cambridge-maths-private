"""Audit check qx19: initial value theorem on examples, and L{f'} = sF - f(0+)."""
import sympy as sp
from mpmath import mp, quad, exp, sin, sqrt, inf, mpf, pi, linspace
t, s = sp.symbols('t s', positive=True)
for f in [sp.cos(3*t), sp.exp(2*t)*(5+t), 1+sp.sqrt(t), t**2*sp.exp(-t), sp.exp(-t)*sp.sin(t)-7]:
    F = sp.laplace_transform(f, t, s, noconds=True)
    G = sp.laplace_transform(sp.expand(sp.diff(f, t)), t, s, noconds=True)
    L0 = sp.limit(f, t, 0, '+'); L1 = sp.limit(s*F, s, sp.oo)
    d = sp.simplify(G - (s*F - L0))
    dn = max(abs(sp.N(d.subs(s, v))) for v in (sp.Rational(7,2), 5, 11))
    assert sp.simplify(L0-L1) == 0 and dn < 1e-12
    print(f, '| f(0+) =', L0, '| lim sF =', L1, '| L{f\'}-(sF-f(0+)) ~', dn)
# hypothesis matters: f = sin(1/t) has no f(0+), yet sF(s) = int e^{-u} sin(s/u) du -> 0
# with v=1/u: int_0^oo e^{-1/v} sin(s v)/v^2 dv = -Im-type quadosc
from mpmath import quadosc
mp.dps = 20
for S in (1, 10, 100):
    val = quadosc(lambda v: exp(-1/v)*sin(S*v)/v**2 if v > 0 else mpf(0), [0, inf], omega=S)
    print('sin(1/t): s =', S, ' sF(s) =', mp.nstr(val, 8))
assert abs(val) < 1e-3
print('ALL CHECKS PASS')
