"""Blind audit check for IB/2015/P4/q16A (Claude Opus 5.5 fresh auditor)."""
import sympy as sp
x, m, A, B, C, c, k = sp.symbols('x m A B C c k')
u = sp.Function('u')(x)
f = x**4*u.diff(x)**2 + 4*x**2*u**2
EL = sp.simplify(sp.diff(f, u) - sp.diff(sp.diff(f, u.diff(x)), x))
print("EL for u=y':", sp.expand(EL), "= 0")
print("indicial (u=x^m):", sp.factor(sp.simplify(EL.subs(u, x**m).doit()/x**(m+2))))
ug = A*x + B/x**4
print("general u satisfies EL:", sp.simplify(EL.subs(u, ug).doit()))
print("f_{u'} = 2x^4 u' for general u:", sp.simplify(2*x**4*ug.diff(x)), " (tends to -8B/x at 0)")
# with integration constant c from the 4th-order EL: (x^4 u')' - 4x^2 u = c
print("particular k/x^2 residual:", sp.simplify(sp.diff(x**4*sp.diff(k/x**2, x), x) - 4*x**2*k/x**2), "-> k=-c/6")
y = sp.Rational(1,2)*x**2 + sp.Rational(1,2)
print("y(1), y'(1):", y.subs(x, 1), y.diff(x).subs(x, 1))
print("4th-order EL (x^4 y'')'' - (4x^2 y')':", sp.simplify(sp.diff(x**4*y.diff(x, 2), x, 2) - sp.diff(4*x**2*y.diff(x), x)))
Jval = sp.integrate(x**4*y.diff(x, 2)**2 + 4*x**2*y.diff(x)**2, (x, 0, 1))
print("stationary J =", Jval)
# first variation with eta(1)=eta'(1)=0: integrand 2(x^4 y'' eta'' + 4x^2 y' eta') = 2 (x^4 eta')'
eta = sp.Function('eta')(x)
print("first-variation integrand minus 2(x^4 eta')':", sp.simplify(2*(x**4*y.diff(x, 2)*eta.diff(x, 2) + 4*x**2*y.diff(x)*eta.diff(x)) - 2*sp.diff(x**4*eta.diff(x), x)))
# sample perturbations: J[y+eps*eta] = 1 + eps^2 J[eta]
e = sp.symbols('e')
for et in [(1-x)**2, (1-x)**2*x, (1-x)**2*sp.cos(x), (1-x)**3*(2+x)]:
    yy = y + e*et
    Je = sp.expand(sp.integrate(sp.expand(x**4*yy.diff(x, 2)**2 + 4*x**2*yy.diff(x)**2), (x, 0, 1)))
    print("eta =", et, ": J =", sp.simplify(Je))
