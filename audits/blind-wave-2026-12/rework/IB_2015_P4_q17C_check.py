import numpy as np, sympy as sp
from scipy.optimize import brentq
x, t = sp.symbols('x t', positive=True)
h = sp.exp(-x**2); X = x + t*h; tc = sp.sqrt(sp.E/2); xs = 1/sp.sqrt(2)
S = sp.simplify
assert S(sp.diff(X, x).subs({x: xs, t: tc})) == 0
assert S(sp.diff(X, x, 2).subs({x: xs, t: tc})) == 0
print("X''' at onset =", S(sp.diff(X, x, 3).subs({x: xs, t: tc})), " X =", S(X.subs({x: xs, t: tc})))
assert S(sp.diff(X, x, 3).subs({x: xs, t: tc})) == 4 and S(X.subs({x: xs, t: tc}) - sp.sqrt(2)) == 0
tcn = float(tc)
f = lambda s, T: s + T*np.exp(-s*s); df = lambda s, T: 1 - 2*s*T*np.exp(-s*s)
g = np.linspace(-6, 6, 600001)
for T in (0.3, 0.8, 1.1, 0.999*tcn, 1.001*tcn, 1.5, 3.0):
    sc = int((np.diff(np.sign(df(g, T))) != 0).sum())
    print("t=%.4f  sign changes of dX/dx0: %d" % (T, sc)); assert sc == (0 if T < tcn else 2)
a, b = brentq(df, 0, 2**-.5, args=(1.5,)), brentq(df, 2**-.5, 5, args=(1.5,))
assert f(a, 1.5) > f(b, 1.5); print("t=1.5: local max at x0=%.4f, local min at x0=%.4f" % (a, b))
def u(T, y): return np.exp(-brentq(lambda s: f(s, T) - y, -20, 20, xtol=1e-14, rtol=1e-14)**2)
e = 1e-4
for T, y in ((.3, .5), (.7, -1.), (1., 1.3), (1.1, 2.)):
    r = (u(T+e, y)-u(T-e, y))/(2*e) + u(T, y)*(u(T, y+e)-u(T, y-e))/(2*e)
    assert abs(r) < 1e-5
print("Burgers residual small; snapshots u(t,x):")
ys = np.arange(-2, 3.01, .5); print("   x  ", *("%6.1f" % y for y in ys))
for T in (0, .5, .9, tcn): print("t=%.3f" % T, *("%6.3f" % u(T, y) for y in ys))
for d in (1e-3, 1e-4, 1e-5):
    print("cube-root ratio at onset, x-sqrt2=%.0e: %.4f" % (d, (u(tcn, 2**.5+d)-np.exp(-.5))/(-np.sqrt(2)*np.exp(-.5)*(1.5*d)**(1/3))))
print("PASS")
