"""Audit check for IB/analysis-ii/sheet-2/qx19 (blind rework, Claude Opus 5.5 auditor).
Supplements (does not replace) the proof:
 1. discrete metric axioms on exact rational samples;
 2. delta = 1/2 works for every f: (R,d') -> (R,d) (the d'-ball of radius 1/2 is a singleton);
 3. a non-constant function (R,d) -> (R,d') fails continuity at a jump: exhibited explicitly
    for f = indicator of [0,oo): x_n = -1/n -> 0 in d, but d'(f(x_n), f(0)) = 1 for all n;
 4. constant functions: preimage of any set is empty or all of R (checked on finite sample)."""
from fractions import Fraction as F
import itertools, random

def dd(x, y):  # discrete metric
    return 0 if x == y else 1

random.seed(20261216)
pts = [F(random.randint(-50, 50), random.randint(1, 9)) for _ in range(40)] + [F(0), F(1, 3)]
# 1. metric axioms
for x, y, z in itertools.product(pts[:20], repeat=3):
    assert dd(x, y) >= 0 and (dd(x, y) == 0) == (x == y) and dd(x, y) == dd(y, x)
    assert dd(x, z) <= dd(x, y) + dd(y, z)
print("discrete metric axioms: ok on", 20**3, "triples")

# 2. delta = 1/2: d'(x,y) < 1/2 implies x == y, hence |f(x)-f(y)| = 0 < eps for any f
fs = [lambda t: t**3 - 7*t, lambda t: 1 if t.denominator % 2 == 0 else -5, lambda t: F(t.numerator % 17)]
for f in fs:
    for x, y in itertools.product(pts, repeat=2):
        if dd(x, y) < F(1, 2):
            assert x == y and abs(f(x) - f(y)) == 0
print("delta=1/2 works for sample (arbitrary) functions: ok")

# 3. non-constant indicator is discontinuous at 0 from (R,d) to (R,d')
g = lambda t: 1 if t >= 0 else 0
for n in range(1, 2001):
    xn = F(-1, n)
    assert abs(xn - 0) <= F(1, n) and dd(g(xn), g(F(0))) == 1
print("indicator of [0,oo): x_n=-1/n -> 0 but d'(g(x_n),g(0)) = 1 for n<=2000: ok")

# 4. constant function: preimage of any subset of a finite codomain sample is {} or the whole domain sample
c = lambda t: F(42)
vals = [F(42), F(0), F(1)]
for r in range(len(vals) + 1):
    for V in itertools.combinations(vals, r):
        pre = {x for x in pts if c(x) in V}
        assert pre == set() or pre == set(pts)
print("constant map preimages are empty or everything: ok")
