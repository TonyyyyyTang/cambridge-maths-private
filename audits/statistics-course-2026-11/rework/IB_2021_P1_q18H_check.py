"""Checks: sum of Exp(1), -log U, and the (uniformly) most powerful test for x^theta densities."""
import math
import numpy as np
import sympy as sp

t, x, th = sp.symbols('t x theta', positive=True)
# normalising constant and mgf of Exp(1) at t = -s < 1
assert sp.simplify(sp.integrate(x**th, (x, 0, 1)) - 1/(th + 1)) == 0
s = sp.symbols('s', positive=True)
assert sp.simplify(sp.integrate(sp.exp(-s*x)*sp.exp(-x), (x, 0, sp.oo)) - 1/(1 + s)) == 0

def G(n, c):                                   # Gamma(n,1) cdf, integer n
    return 1 - math.exp(-c)*sum(c**j/math.factorial(j) for j in range(n))
def q(n, a):                                   # lower a-quantile
    lo, hi = 0.0, 200.0
    for _ in range(200):
        m = (lo + hi)/2
        lo, hi = (m, hi) if G(n, m) < a else (lo, m)
    return (lo + hi)/2

# n = 1: reject iff X >= 1 - alpha
assert abs(math.exp(-q(1, .05)) - .95) < 1e-12
rng = np.random.default_rng(3)
n, al = 5, .05
c = q(n, al)
U = rng.random((400000, n))
T0 = -np.log(U).sum(1)
assert abs((T0 <= c).mean() - al) < 2e-3
assert abs(T0.mean() - n) < .02 and abs(T0.var() - n) < .06
for theta in (.5, 1., 3.):
    X = U**(1/(theta + 1))                     # inverse cdf of (theta+1)x^theta
    T = -np.log(X).sum(1)
    p = (T <= c).mean()
    assert abs(p - G(n, (1 + theta)*c)) < 4e-3
    rival = (X.min(1) >= 1 - al**(1/n)).mean() # another size-alpha test
    assert p > rival and p > al
# wrong tail would have power below its size
assert 1 - G(n, 2*q(n, 1 - al)) < al
print("PASS: Exp/Gamma facts, size alpha, power G_n((1+theta)c), lower tail of -sum log X is the rejecting tail")
