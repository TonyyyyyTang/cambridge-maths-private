"""Exact & high-precision verification for IB/2023/P2/q7H."""
import math
import random

def f(x, y, z):
    return x**2 + y**4 + z**6

# Solve t + 2*t^(1/3) + 3*t^(1/5) = b by bisection for general b > 0
def phi(b):
    lo, hi = 0.0, max(1.0, b)
    for _ in range(100):
        mid = 0.5 * (lo + hi)
        val = mid + 2.0 * (mid ** (1.0/3.0)) + 3.0 * (mid ** (1.0/5.0))
        if val < b:
            lo = mid
        else:
            hi = mid
    t = 0.5 * (lo + hi)
    return t**2 + t**(4.0/3.0) + t**(6.0/5.0), t

val6, t6 = phi(6.0)
print(f"At b=6: t={t6:.15f}, (x,y,z)=({t6:.12f}, {t6**(1/3):.12f}, {t6**(1/5):.12f}), phi(6)={val6:.15f}")
assert abs(t6 - 1.0) < 1e-14 and abs(val6 - 3.0) < 1e-14

# Verify global minimality of L(x, y, z, 2) = x^2 + y^4 + z^6 - 2(x + 2y + 3z - 6)
# via algebraic factorisation identities and random sampling
rng = random.Random(42)
for _ in range(10000):
    x = rng.uniform(-5, 5)
    y = rng.uniform(-5, 5)
    z = rng.uniform(-5, 5)
    L_diff = (x**2 + y**4 + z**6 - 2*(x + 2*y + 3*z - 6)) - 3.0
    rhs = (x - 1)**2 + (y - 1)**2 * ((y + 1)**2 + 2) + (z - 1)**2 * ((z**2 + z)**2 + 2*(z + 1)**2 + 3)
    assert abs(L_diff - rhs) < 1e-9
    assert L_diff >= -1e-12

# Verify numerical derivative phi'(6) = 2 and sandwich 2*delta <= phi(6+delta) - 3 <= 2*delta + delta^2
for eps in [1e-2, 1e-4, 1e-6, 1e-8]:
    p_plus, _ = phi(6.0 + eps)
    p_minus, _ = phi(6.0 - eps)
    cdiff = (p_plus - p_minus) / (2 * eps)
    print(f"eps={eps:.0e}: central diff phi'(6) = {cdiff:.12f}, err = {abs(cdiff - 2.0):.2e}")
    assert p_plus - 3.0 >= 2*eps - 1e-15 and p_plus - 3.0 <= 2*eps + eps**2 + 1e-15
    assert p_minus - 3.0 >= -2*eps - 1e-15 and p_minus - 3.0 <= -2*eps + eps**2 + 1e-15
    assert abs(cdiff - 2.0) < 1e-3

print("ALL CHECKS PASSED")
