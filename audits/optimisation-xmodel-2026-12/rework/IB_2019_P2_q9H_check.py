"""Numerical verification for IB/2019/P2/q9H (max log(xyz) on unit sphere/ball)."""
import math
import random

opt_val = -1.5 * math.log(3.0)
x_star = 1.0 / math.sqrt(3.0)
assert abs(math.log(x_star**3) - opt_val) < 1e-15

# Verify Lagrangian L(x,y,z,3/2) <= opt_val over all (0, inf)^3
rng = random.Random(2019)
for _ in range(20000):
    x = rng.uniform(1e-4, 5.0)
    y = rng.uniform(1e-4, 5.0)
    z = rng.uniform(1e-4, 5.0)
    L = math.log(x*y*z) - 1.5 * (x*x + y*y + z*z - 1.0)
    assert L <= opt_val + 1e-12

# Check feasible points on sphere and inside ball
max_sphere = -1e9
max_ball = -1e9
for _ in range(50000):
    a, b, c = rng.random(), rng.random(), rng.random()
    r = math.sqrt(a*a + b*b + c*c)
    xs, ys, zs = a/r, b/r, c/r
    val_s = math.log(xs*ys*zs)
    max_sphere = max(max_sphere, val_s)
    assert val_s <= opt_val + 1e-12
    rad = rng.random() ** (1/3)
    val_b = math.log((rad*xs)*(rad*ys)*(rad*zs))
    max_ball = max(max_ball, val_b)
    assert val_b <= opt_val + 1e-12

print(f"Exact optimum: (x,y,z) = (1/sqrt(3), 1/sqrt(3), 1/sqrt(3)), max = -3/2 log(3) = {opt_val:.12f}")
print(f"Random sphere max = {max_sphere:.12f}, random ball max = {max_ball:.12f}")
print("ALL CHECKS PASSED")
