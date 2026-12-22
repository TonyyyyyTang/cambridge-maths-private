"""Sample size for a 95% normal-mean interval of length <= eps."""
import math
from fractions import Fraction as F
import numpy as np
from scipy.stats import norm
from scipy.optimize import minimize_scalar

assert abs(norm.sf(1.960)-0.025) < 1e-5
assert (2*F(196, 100))**2 == F(153664, 10000)
for s2, eps in ((1, .5), (4, .3), (2.5, 1), (.01, 5)):
    n = max(1, math.ceil(15.3664*s2/eps**2))
    L = lambda m: 2*1.96*math.sqrt(s2/m)
    assert L(n) <= eps and (n == 1 or L(n-1) > eps)
# central interval is the shortest [xbar-a, xbar+b] with coverage 0.95
g = lambda p: norm.ppf(1-p)-norm.ppf(.05-p)
m = minimize_scalar(g, bounds=(1e-6, .05-1e-6), method="bounded")
assert abs(m.x-.025) < 1e-4 and abs(m.fun-2*1.96) < 1e-3
# necessity: Bayes bound on average coverage tends to 2 Phi(eps sqrt n/(2 sigma)) - 1
s2, eps, n = 1, .5, 61
lim = 2*norm.cdf(eps*math.sqrt(n/s2)/2)-1
b = [2*norm.cdf(eps/2*math.sqrt(n/s2+1/t))-1 for t in (1, 100, 1e6)]
assert b[0] > b[1] > b[2] > lim and b[2]-lim < 1e-6 and lim < .95
assert 2*norm.cdf(eps*math.sqrt(62)/2)-1 > .95
rng = np.random.default_rng(2)
xb = 3+2*rng.standard_normal((200000, 10)).mean(1)
cov = (abs(xb-3) <= 1.96*2/math.sqrt(10)).mean(); assert abs(cov-.95) < .003
print("n >= 15.3664 sigma^2/eps^2; simulated coverage", cov)
print("PASS IB/2008/P3/q8H")
