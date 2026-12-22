"""Illustration on explicit compact sets of the two constructions in the proof."""
import math, random
random.seed(4)
# (a) greedy eps-net on a fine sample of the unit circle and of the closed unit square in R^2
circle = [(math.cos(2*math.pi*k/2000), math.sin(2*math.pi*k/2000)) for k in range(2000)]
square = [(i/50, j/50) for i in range(51) for j in range(51)]
def net(C, eps):
    c = []
    for v in C:
        if all(math.dist(v, w) >= eps for w in c): c.append(v)
    return c
for C in (circle, square):
    for eps in (1.0, 0.5, 0.2):
        c = net(C, eps)
        assert all(math.dist(a, b) >= eps for i, a in enumerate(c) for b in c[:i])
        assert all(any(math.dist(v, w) < eps for w in c) for v in C)
# separated points have disjoint eps/2 balls, so in the square of side 1 the net has boundedly many points
    # area count: N*pi*(eps/2)^2 <= (1+eps)^2
for eps in (0.5, 0.2):
    assert len(net(square, eps))*math.pi*(eps/2)**2 <= (1+eps)**2
# (b) C=[0,1], cover by balls B(c,r): at v the largest admissible radius is max_c (r-|v-c|)
cov = [(-0.1, 0.25), (0.3, 0.3), (0.65, 0.2), (0.9, 0.2)]
lam = lambda v: max(r-abs(v-c) for c, r in cov)
leb = min(lam(k/10**5) for k in range(10**5+1))
assert leb > 0
eps = leb*0.99
chosen = set()
for v in net([(k/1000,) for k in range(1001)], eps):
    i = next(i for i, (c, r) in enumerate(cov) if abs(v[0]-c)+eps <= r)   # B_eps(v) in U_i
    chosen.add(i)
assert all(any(abs(k/10**4-cov[i][0]) < cov[i][1] for i in chosen) for k in range(10**4+1))
# compactness is needed: C=(0,1], U_n=(1/n,2). For any eps<=1, v=eps/2 lies in C but B_eps(v)
# contains the negative point v-0.9*eps, which is in no U_n; so no Lebesgue number exists.
for eps0 in (1.0, 0.1, 1e-3, 1e-6):
    v = eps0/2; q = v-0.9*eps0
    assert 0 < v <= 1 and abs(q-v) < eps0 and q < 0
    assert not any(1/n < q < 2 for n in range(1, 1000))
print("PASS greedy nets finite and covering; Lebesgue number", round(leb, 5), "gives finite subcover", sorted(chosen))
