"""Blind audit check for IB/2008/P1/q14D (Claude Opus 5.5 fresh auditor)."""
import sympy as sp
from scipy.integrate import quad
import math

x, k, a, x2, y2 = sp.symbols('x k a x_2 y_2', positive=True)
p = sp.Symbol('p', real=True)
c = sp.Function('c')

# Lagrangian f = sqrt(1+p^2)/c(x); df/dp = p/(c sqrt(1+p^2))
f = sp.sqrt(1+p**2)/c(x)
fp = sp.diff(f, p)
print("df/dy' =", sp.simplify(fp))
# set df/dy' = 1/k and solve for p
sols = sp.solve(sp.Eq(fp, 1/k), p)
print("solutions of df/dy' = 1/k for y':", [sp.simplify(s) for s in sols])
# verify p = c/sqrt(k^2-c^2) satisfies p/sqrt(1+p^2) = c/k  (for k>c>0)
cc = sp.Symbol('cc', positive=True)
pp = cc/sp.sqrt(k**2-cc**2)
print("check p/sqrt(1+p^2) - c/k (k>c):", sp.simplify((pp/sp.sqrt(1+pp**2) - cc/k).subs(k, cc+sp.Symbol('d', positive=True))))

# c = a x, k = a x2: y' = x/sqrt(x2^2-x^2)
yp = sp.simplify((a*x/sp.sqrt(k**2-(a*x)**2)).subs(k, a*x2))
print("y' with c=ax, k=a x2:", yp)
y = y2 - sp.sqrt(x2**2-x**2)
print("y = y2 - sqrt(x2^2-x^2): y' - formula =", sp.simplify(sp.diff(y, x) - x/sp.sqrt(x2**2-x**2)),
      "; y(x2) - y2 =", sp.simplify(y.subs(x, x2) - y2))
print("(y2-y)^2 - (x2^2-x^2) =", sp.simplify((y2-y)**2 - (x2**2-x**2)))
# direct check of EL for f with c=ax on the circle: d/dx(f_p) = 0
fpx = (p/(a*x*sp.sqrt(1+p**2))).subs(p, sp.diff(y, x))
dd = sp.Symbol('dd', positive=True)  # x2 = x + dd > x
print("f_{y'} on the path minus 1/(a x2):", sp.simplify(sp.powsimp((fpx - 1/(a*x2)).subs(x2, x+dd), force=True)))

# integral relation y2-y1 = int c/sqrt(k^2-c^2) dx, numeric check for c=ax, k=a x2
A_, X1, X2 = 1.7, 0.6, 2.3
I, err = quad(lambda t: A_*t/math.sqrt((A_*X2)**2-(A_*t)**2), X1, X2)
print("numeric integral (improper at x2) =", I, " sqrt(x2^2-x1^2) =", math.sqrt(X2**2-X1**2))

# a stationary path is a minimum candidate: numerically compare T along circle vs straight line
Y2 = 5.0; Y1 = Y2 - math.sqrt(X2**2-X1**2)
def T_path(yfun_p):
    return quad(lambda t: math.sqrt(1+yfun_p(t)**2)/(A_*t), X1, X2, limit=200)[0]
Tcirc = quad(lambda t: (X2/math.sqrt(X2**2-t**2))/(A_*t), X1, X2, limit=200)[0]
slope = (Y2-Y1)/(X2-X1)
Tline = T_path(lambda t: slope)
print("T(circle) =", Tcirc, " T(straight line) =", Tline, " circle shorter:", Tcirc < Tline)
