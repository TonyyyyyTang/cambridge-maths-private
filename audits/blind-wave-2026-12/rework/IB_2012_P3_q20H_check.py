import numpy as np
from scipy.optimize import linprog
rng = np.random.default_rng(3); n = 400000
acc = lambda X, th: np.where(th > 20, X >= th-8, X <= th+8)
for th in (-5., 12., 19.5, 20.5, 27., 45.):
    X = rng.uniform(th-10, th+10, n)
    c1, c2 = acc(X, th).mean(), (abs(X-th) <= 9).mean()
    print("theta=%5.1f coverage C1 %.4f C2 %.4f" % (th, c1, c2)); assert max(abs(c1-.9), abs(c2-.9)) < .003
g = np.arange(-40, 80, .01) + .005
s = g[acc(0., g)]; print("X=0: C1 from %.2f to %.2f" % (s.min()-.005, s.max()+.005))
assert abs(s.min()-.005+8) < 1e-6 and abs(s.max()+.005-20) < 1e-6
# expected length at theta=20 directly from the definition of C1
Xs = rng.uniform(10, 30, 4000); L = np.array([acc(X, g).sum()*.01 for X in Xs])
b1 = np.array([(min(30, 40) - max(10, th-8))/20 if th > 20 else (min(30, th+8)-10)/20 for th in g]).clip(0)
b2 = np.array([min(30, th+9) - max(10, th-9) for th in g]).clip(0)/20
print("E L1: simulation %.3f, integral of beta %.4f;  E L2: integral %.4f" % (L.mean(), b1.sum()*.01, b2.sum()*.01))
assert abs(b1.sum()*.01-16.2) < 1e-3 and abs(b2.sum()*.01-18) < 1e-3 and abs(L.mean()-16.2) < .1
assert (b1 <= b2 + 1e-12).all()
# most powerful size-0.1 test by linear programming on cells of width 1/2
for d in (.5, 1, 5, 12, 17.5, 18.5, 19.5, 25):
    cells = np.arange(0, 60, .5)
    f0 = ((cells >= 10+d) & (cells < 30+d))/40; f1 = ((cells >= 10) & (cells < 30))/40
    r = linprog(-f1, A_ub=[f0], b_ub=[.1], bounds=(0, 1))
    print("theta0=%.1f: LP min Type II %.4f, beta(theta0) %.4f" % (20+d, 1+r.fun, max(0, 18-d)/20))
    assert abs(1+r.fun - max(0, 18-d)/20) < 1e-8
print("PASS")
