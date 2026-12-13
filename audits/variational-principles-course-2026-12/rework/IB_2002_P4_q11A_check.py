"""Audit check for IB/2002/P4/q11A (Claude Opus 5.5 fresh auditor)."""
import sympy as sp
x, A, B, C, D = sp.symbols('x A B C D')
y = sp.Function('y')
Y, Yp, Ypp = sp.symbols('Y Yp Ypp')
f = x**4*Ypp**2 + 4*Y**2*Yp
sub = {Y: y(x), Yp: y(x).diff(x), Ypp: y(x).diff(x, 2)}
EL = (sp.diff(f, Y).subs(sub) - sp.diff(sp.diff(f, Yp).subs(sub), x)
      + sp.diff(sp.diff(f, Ypp).subs(sub), x, 2))
print("EL expression:", sp.expand(EL))
print("equals (2x^4 y'')'' ?", sp.simplify(EL - sp.diff(2*x**4*y(x).diff(x, 2), x, 2)) == 0)
# Cross-check against sympy's own higher-order Euler-Lagrange routine
from sympy.calculus.euler import euler_equations
L = x**4*y(x).diff(x, 2)**2 + 4*y(x)**2*y(x).diff(x)
print("sympy euler_equations:", euler_equations(L, y(x), x))
# general solution
gen = sp.dsolve(sp.Eq(sp.diff(x**4*y(x).diff(x, 2), x, 2), 0))
print("dsolve general solution:", gen)
yg = A/x + B/x**2 + C*x + D
print("ansatz satisfies EL:", sp.simplify(sp.diff(x**4*sp.diff(yg, x, 2), x, 2)) == 0)
# conditions
eqs = [sp.Eq(sp.limit(x**2*yg, x, 0), 0), sp.Eq(sp.limit(x*(yg.subs(B, 0)), x, 0), 1),
       sp.Eq(yg.subs(x, 1), 2), sp.Eq(sp.diff(yg, x).subs(x, 1), 0)]
print("x^2 y -> B:", sp.limit(x**2*yg, x, 0), "; x y (B=0) ->", sp.limit(x*yg.subs(B, 0), x, 0))
sol = sp.solve([B, A - 1, yg.subs(x, 1) - 2, sp.diff(yg, x).subs(x, 1)], [A, B, C, D], dict=True)
print("constants:", sol)
ys = yg.subs(sol[0])
print("y =", ys)
print("checks: x^2y->", sp.limit(x**2*ys, x, 0), ", xy->", sp.limit(x*ys, x, 0),
      ", y(1)=", ys.subs(x, 1), ", y'(1)=", sp.diff(ys, x).subs(x, 1),
      ", EL residual:", sp.simplify(sp.diff(x**4*sp.diff(ys, x, 2), x, 2)))
# 4y^2y' is a total derivative: d/dx(4y^3/3)
print("4y^2y' - d/dx(4y^3/3) =", sp.simplify(4*y(x)**2*y(x).diff(x) - sp.diff(sp.Rational(4, 3)*y(x)**3, x)))
# note: the functional diverges at x=0 for this extremal
integrand = (x**4*sp.diff(ys, x, 2)**2 + 4*ys**2*sp.diff(ys, x)).simplify()
print("integrand on extremal:", sp.factor(integrand), "; int_eps^1 as eps->0:",
      sp.limit(sp.integrate(integrand, (x, sp.Symbol('e', positive=True), 1)), sp.Symbol('e', positive=True), 0, '+'))
