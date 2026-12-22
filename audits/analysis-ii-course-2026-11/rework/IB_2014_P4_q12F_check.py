import sympy as sp
import numpy as np
x, y = sp.symbols('x y', real=True)
h = x*y*sp.sin(1/x)
assert sp.simplify(sp.diff(h, x) - (y*sp.sin(1/x) - y*sp.cos(1/x)/x)) == 0
assert sp.simplify(sp.diff(h, y) - x*sp.sin(1/x)) == 0
hn = lambda a, b: a*b*np.sin(1/a) if a != 0 else 0.0
# origin: |h|/r <= r/2
rng = np.random.default_rng(0)
for r in (1e-1, 1e-3, 1e-6):
    for th in rng.uniform(0, 2*np.pi, 500):
        assert abs(hn(r*np.cos(th), r*np.sin(th)))/r <= r/2+1e-15
# (0,b), b != 0: x-difference quotients along two null sequences tend to b and -b
for b in (-3.0, 0.01, 2.0):
    for k in (10, 100, 1000):
        s = 1/(2*np.pi*k+np.pi/2); u = 1/(2*np.pi*k-np.pi/2)
        assert abs(hn(s, b)/s - b) < 1e-9*max(1, abs(b))
        assert abs(hn(u, b)/u + b) < 1e-9*max(1, abs(b))
# points with x != 0: first-order remainder is o(r)
gx = sp.lambdify((x, y), sp.diff(h, x)); gy = sp.lambdify((x, y), sp.diff(h, y))
for (a, b) in ((0.3, 2.0), (-0.7, 0.0), (1.5, -4.0)):
    q = []
    for r in (1e-3, 1e-5):
        q.append(max(abs(hn(a+r*np.cos(t), b+r*np.sin(t))-hn(a, b)-r*np.cos(t)*gx(a, b)-r*np.sin(t)*gy(a, b))/r
                     for t in np.linspace(0, 2*np.pi, 60)))
    assert q[1] < 0.05*q[0]
# counterexample g(t)=t^2 sin(1/t): g'(1/(k pi)) = -(-1)^k, while g'(0)=0
t = sp.symbols('t', real=True)
gp = sp.diff(t**2*sp.sin(1/t), t)
for k in range(1, 9):
    assert sp.simplify(gp.subs(t, 1/(k*sp.pi))) == -(-1)**k
assert sp.limit(t*sp.sin(1/t), t, 0) == 0
print("PASS: h differentiable at x!=0 and at the origin, quotients b,-b at (0,b); counterexample derivative oscillates")
