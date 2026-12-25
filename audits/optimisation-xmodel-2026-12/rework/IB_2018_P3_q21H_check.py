"""Numerical verification for IB/2018/P3/q21H (soap powder advertising game)."""
import math
import random

def payoff(x, y, u):
    return sum((xi - yi) / (xi + yi) * ui for xi, yi, ui in zip(x, y, u))

def best_response_A(y, u, X):
    """Exact water-filling / Lagrangian best response x_i(lam) = max(0, sqrt(2*u_i*y_i/lam) - y_i)."""
    # Find lam > 0 such that sum max(0, sqrt(2*u_i*y_i/lam) - y_i) = X
    max_lam = max(2.0 * ui / yi for ui, yi in zip(u, y))
    lo, hi = 1e-12, max_lam
    for _ in range(100):
        mid = 0.5 * (lo + hi)
        s = sum(max(0.0, math.sqrt(2.0 * ui * yi / mid) - yi) for ui, yi in zip(u, y))
        if s > X:
            lo = mid
        else:
            hi = mid
    lam = 0.5 * (lo + hi)
    return [max(0.0, math.sqrt(2.0 * ui * yi / lam) - yi) for ui, yi in zip(u, y)], lam

rng = random.Random(2018)

# Test Part (i): both interior and boundary cases!
# Case 1 (interior): u = [1, 2, 3], y = [2, 3, 5], X = 20
u1, y1, X1 = [1.0, 2.0, 3.0], [2.0, 3.0, 5.0], 20.0
x1_opt, lam1 = best_response_A(y1, u1, X1)
assert all(xi > 0 for xi in x1_opt)
# Compare against closed-form interior formula
denom = sum(math.sqrt(ui * yi) for ui, yi in zip(u1, y1))
x1_closed = [(X1 + sum(y1)) * math.sqrt(ui * yi) / denom - yi for ui, yi in zip(u1, y1)]
assert all(abs(a - b) < 1e-10 for a, b in zip(x1_opt, x1_closed))
p1_opt = payoff(x1_opt, y1, u1)
for _ in range(5000):
    w = [rng.random() for _ in range(3)]
    x_rand = [X1 * wi / sum(w) for wi in w]
    assert payoff(x_rand, y1, u1) <= p1_opt + 1e-10
print(f"Part (i) interior case verified: x* = {[round(v, 5) for v in x1_opt]}, payoff = {p1_opt:.6f}")

# Case 2 (boundary: some x_i* = 0!): u = [1, 10, 10], y = [10, 1, 1], X = 1
u2, y2, X2 = [1.0, 10.0, 10.0], [10.0, 1.0, 1.0], 1.0
x2_opt, lam2 = best_response_A(y2, u2, X2)
assert x2_opt[0] == 0.0 and x2_opt[1] > 0 and x2_opt[2] > 0
p2_opt = payoff(x2_opt, y2, u2)
for _ in range(5000):
    w = [rng.random() for _ in range(3)]
    x_rand = [X2 * wi / sum(w) for wi in w]
    assert payoff(x_rand, y2, u2) <= p2_opt + 1e-10
print(f"Part (i) boundary case verified: x* = {[round(v, 5) for v in x2_opt]}, payoff = {p2_opt:.6f}")

# Test Part (ii): saddle point x*_i = X * u_i / U, y*_i = Y * u_i / U
u = [1.0, 3.0, 5.0, 7.0]
U = sum(u)
X, Y = 11.0, 5.0
x_star = [X * ui / U for ui in u]
y_star = [Y * ui / U for ui in u]
v_star = (X - Y) / (X + Y) * U
assert abs(payoff(x_star, y_star, u) - v_star) < 1e-12

max_dev_A = -1e9
min_dev_B = 1e9
for _ in range(10000):
    wx = [rng.random() ** 2 for _ in u]
    wy = [rng.random() ** 2 for _ in u]
    x_r = [X * w / sum(wx) for w in wx]
    y_r = [Y * w / sum(wy) for w in wy]
    pA = payoff(x_r, y_star, u)
    pB = payoff(x_star, y_r, u)
    max_dev_A = max(max_dev_A, pA)
    min_dev_B = min(min_dev_B, pB)
    assert pA <= v_star + 1e-11
    assert pB >= v_star - 1e-11

# Also check boundary deviations with zeros in x_r or y_r
for k in range(len(u)):
    x_zero = [0.0 if i == k else X / (len(u) - 1) for i in range(len(u))]
    y_zero = [0.0 if i == k else Y / (len(u) - 1) for i in range(len(u))]
    assert payoff(x_zero, y_star, u) < v_star
    assert payoff(x_star, y_zero, u) > v_star

print(f"Part (ii) saddle point verified: v* = {v_star:.6f}, max f(x, y*) = {max_dev_A:.6f} <= v* <= min f(x*, y) = {min_dev_B:.6f}")
print("ALL CHECKS PASSED")
