"""Gauge of B computed only from membership tests, compared with the claimed norms; convexity test for C."""
import random
random.seed(1)
def gauge(member, v):
    lo, hi = 0.0, 1.0                       # largest t with tv in B, by bisection
    while member([hi*c for c in v]): hi *= 2
    for _ in range(80):
        mid = (lo+hi)/2
        if member([mid*c for c in v]): lo = mid
        else: hi = mid
    return 1/lo
cube = lambda x: all(-1 < c < 1 for c in x)
def square(p):      # interior of the convex polygon with the given vertices, by edge orientation
    V = [(1,0),(0,1),(-1,0),(0,-1)]
    return all((V[(i+1)%4][0]-V[i][0])*(p[1]-V[i][1])-(V[(i+1)%4][1]-V[i][1])*(p[0]-V[i][0]) > 0 for i in range(4))
inC = lambda p: abs(p[0])<1 and abs(p[1])<1 and (abs(p[0])-1)**2+(abs(p[1])-1)**2 > 1
for _ in range(2000):
    v = [random.uniform(-5,5) for _ in range(4)]
    assert abs(gauge(cube, v)-max(map(abs, v))) < 1e-9
    w = v[:2]
    assert abs(gauge(square, w)-abs(w[0])-abs(w[1])) < 1e-9
print("cube gauge = max norm, square gauge = l1 norm: ok")
a, b = (0.9,0), (0,0.9); m = (0.45,0.45)
assert inC(a) and inC(b) and not inC(m)
print("C: (0.9,0),(0,0.9) in C, midpoint not in C: ok")
g = lambda v: gauge(inC, v)
print("gauge of C: g(1,0)=%.6f g(0,1)=%.6f g(1,1)=%.6f" % (g((1,0)), g((0,1)), g((1,1))))
assert g((1,1)) > g((1,0))+g((0,1))+1
