"""Exact & numerical verification for IB/2022/P2/q7H."""
from fractions import Fraction
import math
import random

# Minimise -x1 - 3x2
# s.t. x1^2 + x2^2 <= 25
#     -x1 + 2x2 <= 5

x1_star, x2_star = Fraction(3), Fraction(4)
mu1_star, mu2_star = Fraction(1, 4), Fraction(1, 2)
opt_val = -x1_star - 3*x2_star
assert opt_val == -15

# Verify KKT / Lagrangian Sufficiency conditions exactly
g1 = x1_star**2 + x2_star**2 - 25
g2 = -x1_star + 2*x2_star - 5
assert g1 == 0 and g2 == 0
assert mu1_star > 0 and mu2_star > 0
assert -1 + 2*mu1_star*x1_star - mu2_star == 0
assert -3 + 2*mu1_star*x2_star + 2*mu2_star == 0

# Verify completing-the-square identity L(x1, x2, 1/4, 1/2) = 1/4(x1-3)^2 + 1/4(x2-4)^2 - 15
for x1 in [-5, -1, 0, 2, 3, 7]:
    for x2 in [-4, 0, 1, 4, 6]:
        lhs = -x1 - 3*x2 + mu1_star*(x1**2 + x2**2 - 25) + mu2_star*(-x1 + 2*x2 - 5)
        rhs = Fraction(1, 4)*(x1 - 3)**2 + Fraction(1, 4)*(x2 - 4)**2 - 15
        assert lhs == rhs

# Numerical grid + boundary search over feasible region
best_num = 1e9
best_pt = None
# Check boundary of circle x1 = 5 cos t, x2 = 5 sin t
for k in range(100000):
    t = 2 * math.pi * k / 100000
    x1, x2 = 5 * math.cos(t), 5 * math.sin(t)
    if -x1 + 2*x2 <= 5.0 + 1e-12:
        val = -x1 - 3*x2
        if val < best_num:
            best_num = val
            best_pt = (x1, x2)
# Check interior random points
rng = random.Random(2022)
for _ in range(50000):
    r = 5.0 * math.sqrt(rng.random())
    t = 2 * math.pi * rng.random()
    x1, x2 = r * math.cos(t), r * math.sin(t)
    if -x1 + 2*x2 <= 5.0:
        assert -x1 - 3*x2 >= -15.0 - 1e-12

print(f"Exact optimum: (x1*, x2*) = ({x1_star}, {x2_star}), mu* = ({mu1_star}, {mu2_star}), min = {opt_val}")
print(f"Boundary search min = {best_num:.10f} at ({best_pt[0]:.6f}, {best_pt[1]:.6f})")
assert abs(best_num - (-15.0)) < 1e-3 and best_num >= -15.0 - 1e-11
# Also check exact line boundary -x1 + 2x2 = 5, x2 in [0, 4]
for k in range(1001):
    x2 = 4.0 * k / 1000
    x1 = 2*x2 - 5
    assert x1**2 + x2**2 <= 25.0 + 1e-12
    assert -x1 - 3*x2 >= -15.0 - 1e-12
print("ALL CHECKS PASSED")
