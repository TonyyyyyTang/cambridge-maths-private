"""Exact rational & numerical verification for IB/2014/P1/q8H."""
from fractions import Fraction
import random

# Minimise 2x1^2 + 2x2^2 + x3^2 s.t. x1 + x2 + x3 = 1
x1_s, x2_s, x3_s = Fraction(1, 4), Fraction(1, 4), Fraction(1, 2)
lam_s = Fraction(1)
opt_val = 2*x1_s**2 + 2*x2_s**2 + x3_s**2
assert x1_s + x2_s + x3_s == 1
assert opt_val == Fraction(1, 2)

# Verify exact completing-the-square identity for L(x, 1)
for a in [-2, 0, Fraction(1, 4), 1, 3]:
    for b in [-1, Fraction(1, 4), Fraction(1, 2), 2]:
        for c in [-3, Fraction(1, 2), 1]:
            L = 2*a**2 + 2*b**2 + c**2 - lam_s*(a + b + c - 1)
            rhs = 2*(a - Fraction(1, 4))**2 + 2*(b - Fraction(1, 4))**2 + (c - Fraction(1, 2))**2 + Fraction(1, 2)
            assert L == rhs and L >= Fraction(1, 2)

# Random feasible sampling
rng = random.Random(2014)
for _ in range(10000):
    x1 = rng.uniform(-10, 10)
    x2 = rng.uniform(-10, 10)
    x3 = 1.0 - x1 - x2
    assert 2*x1*x1 + 2*x2*x2 + x3*x3 >= 0.5 - 1e-12

print(f"Exact unique minimiser: (x1, x2, x3) = ({x1_s}, {x2_s}, {x3_s}), lam* = {lam_s}, min = {opt_val}")
print("ALL CHECKS PASSED")
