"""Numerical/symbolic checks for the one-sided normal-mean test, n = 9."""
import math
import numpy as np
import sympy as sp
from statistics import NormalDist

N = NormalDist()
# log likelihood ratio f(x|t)/f(x|0) = t*S - n t^2/2 depends on x only through S = sum x_i
t = sp.symbols('t', positive=True)
xs = sp.symbols('x1:10', real=True)
llr = sum(-(x - t)**2/2 + x**2/2 for x in xs)
assert sp.simplify(llr - (t*sum(xs) - sp.Rational(9, 2)*t**2)) == 0

# size at the boundary with quoted percentile 1.65 (rounded) and exact percentile
assert abs((1 - N.cdf(1.65)) - 0.05) < 6e-4
c = 1.65/3
assert abs(c - 0.55) < 1e-12 and abs(9*c - 4.95) < 1e-12
z = N.inv_cdf(0.95)
power = lambda th: 1 - N.cdf(z - 3*th)
assert abs(power(0) - 0.05) < 1e-12
grid = np.linspace(-3, 3, 601)
vals = [power(float(g)) for g in grid]
assert all(b >= a for a, b in zip(vals, vals[1:]))
assert max(v for g, v in zip(grid, vals) if g <= 0) <= 0.05 + 1e-12

# simulation of size and power, against rival tests of the same size
rng = np.random.default_rng(1)
Z = rng.standard_normal((400000, 9))
for th in (0.0, 0.3, 0.8):
    X = Z + th
    ump = (X.mean(1) > z/3).mean()
    assert abs(ump - power(th)) < 4e-3
    two = (abs(X.mean(1)) > N.inv_cdf(0.975)/3).mean()
    one = (X[:, 0] > z).mean()
    if th > 0:
        assert ump > two and ump > one
print("PASS: LR monotone in the sum; n=9 region xbar>0.55 (sum>4.95) has size about 0.05; power increasing; beats rivals")
