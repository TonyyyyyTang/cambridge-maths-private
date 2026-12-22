"""Finite illustrations of the constructions in the proof (they do not replace it)."""
import math, random
random.seed(1)
# (iii)=>(i), witness 1/|x-p|: E = punctured closed unit disc in R^2, p = 0.
p = (0.0, 0.0)
g = lambda x: 1/math.dist(x, p)
for K in (10, 1e3, 1e6):
    x = (0.5/K, 0.0)
    assert 0 < math.dist(x, p) <= 1 and g(x) > K
# (iii)=>(i), witness |x|: E = integer lattice line, closed but unbounded.
for K in (10, 1e3, 1e6):
    assert math.hypot(int(K)+1, 0) > K
# The estimate used for continuity of 1/|x-p|: | |x-p|-|y-p| | <= |x-y|.
for _ in range(5000):
    x, y, q = [tuple(random.uniform(-3, 3) for _ in range(3)) for _ in range(3)]
    assert abs(math.dist(x, q)-math.dist(y, q)) <= math.dist(x, y)+1e-12
# (i)=>(ii), successive coordinate extraction by bisection on a bounded sequence in R^3.
N = 200000
seq = [(math.sin(k), math.cos(k*math.sqrt(2)), math.sin(k*k*0.1)) for k in range(N)]
idx = list(range(N))
for c in range(3):
    lo, hi = -1.0, 1.0
    for _ in range(4):
        mid = (lo+hi)/2
        L = [k for k in idx if seq[k][c] <= mid]; R = [k for k in idx if seq[k][c] > mid]
        idx, lo, hi = (L, lo, mid) if len(L) >= len(R) else (R, mid, hi)
assert len(idx) >= 10
for c in range(3):
    v = [seq[k][c] for k in idx]
    assert max(v)-min(v) <= 2/16+1e-12     # every coordinate stays controlled after later extractions
# |x| <= sum |x_i| : coordinatewise convergence gives convergence.
for _ in range(5000):
    x = [random.uniform(-2, 2) for _ in range(4)]
    assert math.hypot(*x) <= sum(map(abs, x))+1e-12
print("PASS witnesses 1/|x-p| and |x| unbounded; reverse triangle and coordinate extraction checked")
