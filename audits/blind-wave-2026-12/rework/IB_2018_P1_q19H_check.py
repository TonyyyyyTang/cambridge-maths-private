"""Exact least squares for the quadrilateral, plus simulation of the residual sum of squares."""
import numpy as np, sympy as sp
Z = sp.symbols('Z1:5'); th = sp.symbols('t1:4')
Y = [Z[0], Z[1], Z[2], Z[3]-2*sp.pi]
mean = [th[0], th[1], th[2], -sum(th)]
S = sum((y-m)**2 for y, m in zip(Y, mean))
sol = sp.solve([sp.diff(S, a) for a in th], th, dict=True)[0]
D = sum(Z)-2*sp.pi
for i in range(3):
    assert sp.expand(sol[th[i]]-(Z[i]-D/4)) == 0
assert sp.expand(S.subs(sol)-D**2/4) == 0
print("LSE = Z_i-(sum Z-2pi)/4 and RSS=(sum Z-2pi)^2/4 by direct minimisation: ok")
rng = np.random.default_rng(0)
sig = 0.7; theta = np.array([1.1, 1.9, 1.4]); theta = np.append(theta, 2*np.pi-theta.sum())
W = theta+sig*rng.normal(size=(10**6, 4))
X = np.vstack([np.eye(3), -np.ones(3)]); y = W-np.array([0, 0, 0, 2*np.pi])
H = X@np.linalg.solve(X.T@X, X.T); rss = ((y-y@H)**2).sum(1)
q = rss/sig**2
print("RSS/sigma^2 mean, var (chi2_1: 1, 2):", q.mean(), q.var(), " P(<=3.841459)=", (q <= 3.841459).mean())
assert abs(q.mean()-1) < .01 and abs(q.var()-2) < .05 and abs((q <= 3.841459).mean()-.95) < .002
# part (a) for a generic design n=9,p=4: RSS/sigma^2 ~ chi2_5
X = rng.normal(size=(9, 4)); y = (X@[1, -2, .5, 3])+sig*rng.normal(size=(400000, 9))
H = X@np.linalg.solve(X.T@X, X.T); q = ((y-y@H)**2).sum(1)/sig**2
print("generic n=9,p=4 mean, var (5, 10):", q.mean(), q.var()); assert abs(q.mean()-5) < .03 and abs(q.var()-10) < .2
