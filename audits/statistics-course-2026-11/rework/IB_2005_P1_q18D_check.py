import math
import sympy as sp
from scipy.integrate import quad
from scipy.optimize import minimize_scalar
from scipy.stats import norm
import numpy as np
x, c = sp.symbols('x c', positive=True)
f0 = x*sp.exp(-x**2/2)/2; f1 = sp.exp(-x**2/2)/sp.sqrt(2*sp.pi)   # x>0; both even
assert sp.simplify(2*sp.integrate(f0, (x, 0, sp.oo)) - 1) == 0
assert sp.simplify(f1/f0 - sp.sqrt(2/sp.pi)/x) == 0
size = 2*sp.integrate(f0, (x, 0, c)); assert sp.simplify(size - (1-sp.exp(-c**2/2))) == 0
F0 = lambda t: abs(t)*math.exp(-t*t/2)/2
for a in [0.01, 0.05, 0.3, 0.5, 0.9, 0.99]:
    k = math.sqrt(-2*math.log(1-a))
    assert abs(2*quad(F0, 0, k)[0]-a) < 1e-9
    pw = 2*norm.cdf(k)-1
    assert abs(2*quad(norm.pdf, 0, k)[0]-pw) < 1e-9
    # rival regions of the same size have no more power: {u<|x|<v}, {|x|>w}, {x<s}
    for frac in np.linspace(0.05, 0.95, 10):
        lo = frac*(1-a); u = math.sqrt(-2*math.log(1-lo)); v = math.sqrt(-2*math.log(1-lo-a))
        assert 2*(norm.cdf(v)-norm.cdf(u)) <= pw + 1e-12
    w = math.sqrt(-2*math.log(a)); assert 2*norm.sf(w) <= pw + 1e-12
    s = -math.sqrt(-2*math.log(2*a)) if a < .5 else math.sqrt(-2*math.log(2*(1-a)))
    assert norm.cdf(s) <= pw + 1e-12
S = lambda k: 1-math.exp(-k*k/2) + 2-2*norm.cdf(k)
r = minimize_scalar(S, bounds=(0.01, 5), method='bounded', options={'xatol': 1e-10})
assert abs(r.x - math.sqrt(2/math.pi)) < 1e-5
a = 1-math.exp(-1/math.pi)
assert abs(1-math.exp(-r.x**2/2)-a) < 1e-5
grid = np.linspace(0, 10, 100001); g = 1-np.exp(-grid**2/2)+2*norm.sf(grid)
assert g.min() >= S(math.sqrt(2/math.pi)) - 1e-12
# unrestricted lower bound: integral of min(f0,f1)
c0 = math.sqrt(2/math.pi)
m = 2*(quad(F0, 0, c0)[0] + quad(norm.pdf, c0, np.inf)[0])
assert abs(m - S(c0)) < 1e-9
print("optimal size", a, "beta", 2*norm.sf(c0), "min sum", m)
print("PASS: LR, size, power, rivals and minimising size verified")
