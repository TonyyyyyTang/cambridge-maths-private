"""MLE, unbiasedness, variance and asymptotic interval for the step density."""
import numpy as np
from sympy import symbols, integrate, simplify, Rational as R, expand
from scipy.stats import norm
t, x = symbols("theta x", positive=True)
m = lambda k: integrate(x**k/2, (x, 0, 1))+integrate(x**k/(2*t), (x, 0, t))
assert simplify(m(0)-1) == 0
assert simplify(4*m(1)-1-t) == 0
v = simplify(16*(m(2)-m(1)**2))
assert expand(v-(5*t**2-6*t+5)/3) == 0
assert min(v.subs(t, R(k, 100)) for k in range(101)) == R(16, 15)
assert max(v.subs(t, R(k, 100)) for k in range(101)) == R(5, 3)

rng = np.random.default_rng(3)
def sample(th, size):
    u = rng.random(size); return np.where(rng.random(size) < .5, u, th*u)
# the likelihood is approached at an order statistic from the right
def logL(th, X): return (np.log(.5+(X < th)/(2*th))).sum()
for th in (.2, .5, .9):
    for n in (1, 2, 5, 30):
        X = np.sort(sample(th, n)); k = np.arange(1, n+1)
        val = k*np.log(1+1/X)-n*np.log(2)
        grid = np.linspace(1e-4, 1-1e-4, 4001)
        assert max(logL(g, X) for g in grid) < val.max()+1e-12
        j = val.argmax()
        assert abs(logL(X[j]*(1+1e-12), X)-val.max()) < 1e-6
        assert logL(X[j], X) < val.max()-1e-3       # strict inequality: not attained
cov = {}
for th in (.1, .5, .9):
    n, M = 400, 20000
    T = 4*sample(th, (M, n)).mean(1)-1
    assert abs(T.mean()-th) < 5*np.sqrt(float(v.subs(t, th))/n/M)
    h = norm.ppf(.975)*np.sqrt((5*T**2-6*T+5)/(3*n))
    cov[th] = (abs(T-th) <= h).mean(); assert abs(cov[th]-.95) < .008
print("Var = (5t^2-6t+5)/(3n); coverage at nominal 0.95:", cov)
print("PASS IB/2022/P2/q6H")
