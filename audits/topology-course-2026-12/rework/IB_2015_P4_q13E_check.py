"""Audit check for IB/2015/P4/q13E (Claude Opus 5.5 fresh auditor).

The question is proof-based; these checks only supplement the proof:
1. Counterexample f(x)=x+1 on M=[0,oo): isometry, 0 not in the image (SymPy).
2. Illustration of the hint on a compact example: irrational rotation of the
   circle (an isometry of S^1): d(f^n x, x) gets arbitrarily small, as the
   proof predicts (every point is a limit of points f^m(x), m >= 1).
3. Brute force: every distance-preserving self-map of small finite metric
   spaces (compact) is surjective.
"""
import itertools, math, random
import sympy as sp

# 1. counterexample
x, y = sp.symbols('x y', nonnegative=True)
f = lambda t: t + 1
assert sp.simplify(sp.Abs(f(x) - f(y)) - sp.Abs(x - y)) == 0
sol = sp.solve(sp.Eq(f(x), 0), x)
print("1. |f(x)-f(y)| = |x-y| identically; solutions of f(x)=0 in [0,oo):", sol)
assert sol == []
# also the discrete version on N: images are {1,2,...}
print("   f(N) on 0..9 =", [f(n) for n in range(10)], "(0 missing)")

# 2. irrational rotation on the circle, chord/arc metric
alpha = math.sqrt(2) - 1
def arc(a, b):
    t = abs(a - b) % 1.0
    return min(t, 1 - t)
best = []
m = 1.0
for n in range(1, 20001):
    d = arc((n * alpha) % 1.0, 0.0)
    if d < m:
        m = d
        best.append((n, d))
print("2. record-small d(f^n(0),0) for rotation by sqrt2-1:", best[-4:])
assert best[-1][1] < 1e-4

# 3. finite metric spaces: random point sets in the plane with integer coords
random.seed(20261217)
count = 0
for trial in range(200):
    k = random.randint(2, 5)
    pts = [(random.randint(0, 3), random.randint(0, 3)) for _ in range(k)]
    pts = list(dict.fromkeys(pts))
    D = lambda p, q: (p[0]-q[0])**2 + (p[1]-q[1])**2
    for img in itertools.product(range(len(pts)), repeat=len(pts)):
        if all(D(pts[i], pts[j]) == D(pts[img[i]], pts[img[j]])
               for i in range(len(pts)) for j in range(len(pts))):
            count += 1
            assert sorted(img) == list(range(len(pts))), (pts, img)
print("3. checked", count, "isometric self-maps of random finite metric spaces: all surjective")
print("ALL CHECKS PASSED")
