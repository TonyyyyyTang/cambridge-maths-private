"""Chi-squared homogeneity / independence tests for the 2x3 table."""
from sympy import Rational as R, log, exp, N
import numpy as np
from scipy.stats import chi2, chi2_contingency

o = [[20, 20, 20], [20, 50, 20]]
r = [sum(a) for a in o]; c = [sum(a) for a in zip(*o)]; n = sum(r)
assert (r, c, n) == ([60, 90], [40, 70, 40], 150)
e = [[R(r[i]*c[j], n) for j in range(3)] for i in range(2)]
assert e == [[16, 28, 16], [24, 42, 24]]
X2 = sum((o[i][j]-e[i][j])**2/e[i][j] for i in range(2) for j in range(3))
assert X2 == R(50, 7)
G = N(2*sum(o[i][j]*log(o[i][j]/e[i][j]) for i in range(2) for j in range(3)))
assert abs(G-7.242) < 1e-3
assert 5.99 < X2 < 9.21 and 5.99 < G < 9.21
p = float(exp(-X2/2)); assert abs(p-0.0281) < 1e-4
assert abs(chi2.sf(float(X2), 2)-p) < 1e-12
s = chi2_contingency(np.array(o), correction=False)
assert abs(s[0]-50/7) < 1e-12 and s[2] == 2
for q, t in ((.95, [3.84, 5.99, 7.81, 9.49, 11.07, 12.59]), (.99, [6.64, 9.21, 11.34, 13.28, 15.09, 16.81])):
    assert all(abs(chi2.ppf(q, k+1)-v) < 0.006 for k, v in enumerate(t))
# simulate the null under both sampling schemes: rejection rate near 5%
rng = np.random.default_rng(1); M = 40000; pc = np.array(c)/n
def stat(t):
    E = t.sum(2, keepdims=True)*t.sum(1, keepdims=True)/n
    return ((t-E)**2/E).sum((1, 2))
A = np.stack([rng.multinomial(60, pc, M), rng.multinomial(90, pc, M)], 1)
B = rng.multinomial(n, np.outer(np.array(r)/n, pc).ravel(), M).reshape(M, 2, 3)
ra, rb = [(stat(t) > 5.99).mean() for t in (A, B)]
assert abs(ra-.05) < .006 and abs(rb-.05) < .006
print("X2 =", X2, float(X2), " G =", G, " p =", p, " null rejection rates", ra, rb)
print("PASS IB/2004/P2/q10H")
