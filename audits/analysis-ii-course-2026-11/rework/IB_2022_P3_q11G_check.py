"""Checks for the contraction question: cos x = x, and the map f on S = [-1/2,1/2]^2."""
import numpy as np, sympy as sp
x, y = sp.symbols('x y', real=True)
f = sp.Matrix([(sp.cos(x)+sp.cos(y)-1)/2, sp.cos(x)-sp.cos(y)])
J = f.jacobian([x, y])
assert J == sp.Matrix([[-sp.sin(x)/2, -sp.sin(y)/2], [-sp.sin(x), sp.sin(y)]])
assert sp.simplify(sum(e**2 for e in J) - sp.Rational(5, 4)*(sp.sin(x)**2+sp.sin(y)**2)) == 0
# f is not a contraction on R^2: at (pi/2, pi/2) the operator norm is sqrt 2
J0 = J.subs({x: sp.pi/2, y: sp.pi/2})
assert max((J0*J0.T).eigenvals()) == 2
# bounds on S
fn = lambda p: np.array([(np.cos(p[0])+np.cos(p[1])-1)/2, np.cos(p[0])-np.cos(p[1])])
t = np.linspace(-.5, .5, 401); X, Y = np.meshgrid(t, t)
A, B = fn((X, Y))
assert A.min() >= 3/8 and A.max() <= 1/2 + 1e-15 and abs(B).max() <= 1/8
S2 = 1.25*(np.sin(X)**2 + np.sin(Y)**2)
assert S2.max() <= 5/8
K = np.sqrt(5/8); rng = np.random.default_rng(1)
P = rng.uniform(-.5, .5, (2, 200000)); Q = rng.uniform(-.5, .5, (2, 200000))
r = np.linalg.norm(fn(P)-fn(Q), axis=0)/np.linalg.norm(P-Q, axis=0)
assert r.max() <= K < 1
# iterate from three starts; same limit
L = []
for p in ([0., 0.], [.5, -.5], [-.5, .5]):
    p = np.array(p)
    for _ in range(200): p = fn(p)
    L.append(p); assert np.linalg.norm(fn(p)-p) < 1e-14 and abs(p).max() <= .5
assert max(np.linalg.norm(p-L[0]) for p in L) < 1e-14
# cos x = x
assert 0 < float(sp.cos(1)) < 1 and 0 < float(sp.sin(1)) < 1
c = 0.
for _ in range(300): c = np.cos(c)
root = sp.nsolve(sp.cos(x)-x, 0.7, prec=30)
assert abs(c-float(root)) < 1e-14 and abs(c-0.739085133215) < 1e-11
s = np.linspace(-1, 1, 200001); h = s-np.cos(s)
assert (np.diff(np.sign(h)) != 0).sum() == 1
print(f"PASS: S mapped into [3/8,1/2]x[-1/8,1/8], K=sqrt(5/8), max sampled ratio {r.max():.4f}; fixed point ({L[0][0]:.12f}, {L[0][1]:.12f}); cos x=x at {c:.12f}")
