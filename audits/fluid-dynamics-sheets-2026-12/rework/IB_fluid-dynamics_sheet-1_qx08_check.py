"""Blind audit checks: jet striking a wall normally."""
from fractions import Fraction as Fr
import sympy as sp

rho, U, A = Fr(1000), Fr(1), Fr(6, 10000)
F = rho*A*U**2
assert F == Fr(3, 5)
print("F = rho A U^2 =", float(F), "N")

r, Us, As, F_ = sp.symbols('rho U A F', positive=True)
sol = sp.solve(sp.Eq(r*Us*(-Us)*As, -F_), F_)
assert sol == [r*As*Us**2]
print("momentum balance: F =", sol[0])

# Independent test of the control-volume law by direct pressure integration, in the
# two-dimensional analogue (exact free-streamline solution, flux Q per unit width).
# Wall velocity is U s, -1 < s < 1; W = (Q/pi) log((s^2+1)/(1-s^2)), dx = dW/(U s).
s = sp.symbols('s', real=True)
Q = sp.symbols('Q', positive=True)
dW = sp.diff(Q/sp.pi*(sp.log(s**2+1) - sp.log(1-s**2)), s)
dx = sp.simplify(dW/(Us*s))
integrand = sp.simplify(sp.Rational(1, 2)*r*Us**2*(1-s**2)*dx)
F2 = sp.simplify(sp.integrate(integrand, (s, -1, 1)))
assert sp.simplify(F2 - r*Us*Q) == 0
print("2D free-streamline wall pressure integral =", F2, "(= rho U Q)")
