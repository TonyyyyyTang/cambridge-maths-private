"""Checks for the blind rework of IB/analysis-ii/sheet-2/qx63."""
import sympy as sp
from fractions import Fraction
import math
x = sp.symbols('x', real=True)
a = sp.symbols('a1:7', real=True)
F = sum(a[m-1]*sp.sin(m*x) for m in range(1, 7))
D = sum(m*a[m-1]*sp.cos(m*x) for m in range(1, 7))
assert sp.simplify(sp.diff(F, x) - D) == 0
# One-sided derivatives at the endpoints of [-pi,pi].
h = sp.symbols('h', positive=True)
for m in (1, 2, 5):
    assert sp.limit((sp.sin(m*(-sp.pi+h)) - sp.sin(-m*sp.pi))/h, h, 0, '+') == m*(-1)**m
    assert sp.limit((sp.sin(m*(sp.pi-h)) - sp.sin(m*sp.pi))/(-h), h, 0, '+') == m*(-1)**m
# Example 1: a_m=1/m^2; at x=0 the differentiated series is harmonic, S_{2^k} >= 1+k/2.
for k in range(0, 13):
    assert sum(Fraction(1, m) for m in range(1, 2**k + 1)) >= 1 + Fraction(k, 2)
# Example 2: a_{2^k}=2^{-k}; terms c_k=cos(2^k x), c_{k+1}=2c_k^2-1, never tend to 0:
# |c_k| <= 1/2 forces |c_{k+1}| >= 1/2.
assert sp.simplify(sp.cos(2*x) - (2*sp.cos(x)**2 - 1)) == 0
for i in range(-1000, 1001):
    c = i / 1000
    assert max(abs(c), abs(2*c*c - 1)) >= 0.5
assert sum(Fraction(1, 2**k) for k in range(60)) < 2
print("PASS termwise derivative incl. endpoints, harmonic divergence at 0, cos(2^k x) terms not null")
