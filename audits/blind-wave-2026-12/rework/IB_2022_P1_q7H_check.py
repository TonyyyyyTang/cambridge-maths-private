import numpy as np, sympy as sp
X = sp.symbols('x y z'); f = X[0]**2+100*X[1]**2+10000*X[2]**2
H = sp.hessian(f, X); ev = sorted(H.eigenvals()); print("eigenvalues", ev, "condition number", ev[-1]/ev[0])
assert ev[-1]/ev[0] == 10000
A = sp.diag(1, sp.Rational(1, 10), sp.Rational(1, 100)); Y = A*sp.Matrix(X)
g = sp.expand(f.subs(dict(zip(X, Y)), simultaneous=True)); print("f o A =", g)
assert sp.hessian(g, X) == 2*sp.eye(3)
# non-quadratic strongly convex test: f = sum over rows of log cosh(Bx) + alpha|x|^2/2
rng = np.random.default_rng(1)
B = rng.normal(size=(6, 4)); al = 0.5; be = al+np.linalg.eigvalsh(B.T@B)[-1]; b = rng.normal(size=6)
F = lambda x: np.log(np.cosh(B@x-b)).sum()+al*x@x/2
dF = lambda x: B.T@np.tanh(B@x-b)+al*x
xs = np.zeros(4)
for _ in range(20000): xs = xs-dF(xs)/be
assert np.linalg.norm(dF(xs)) < 1e-12
x = 5*rng.normal(size=4); r = 1-al/be; worst = worst2 = 0
for _ in range(60):
    y = x-dF(x)/be
    worst = max(worst, np.linalg.norm(y-xs)/np.linalg.norm(x-xs)/r)
    if F(x)-F(xs) > 1e-9: worst2 = max(worst2, (F(y)-F(xs))/(F(x)-F(xs))/r)
    x = y
print("kappa=%.2f; worst (ratio)/(1-1/kappa): distance %.4f, function gap %.4f" % (be/al, worst, worst2))
assert worst <= 1+1e-9 and worst2 <= 1+1e-9
# sharpness for distance and iteration counts proportional to kappa
for k in (10, 100, 1000, 10000):
    v = np.array([1.0, 1.0]); n = 0
    while np.linalg.norm(v) > 1e-6: v = v*np.array([1-1/k, 0]); n += 1
    print("kappa", k, "iterations to 1e-6:", n, " n/kappa = %.3f" % (n/k), "(log 1e6 = 13.816)")
print("PASS")
