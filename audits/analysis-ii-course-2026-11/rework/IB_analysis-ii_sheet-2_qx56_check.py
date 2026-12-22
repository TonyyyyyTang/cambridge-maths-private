# Exact check of the Schoenberg curve digit identity phi(3^m t) = a_{m+1}, and of the l^infty separation
from fractions import Fraction as Q
import random, itertools
random.seed(2)
def phi(t):
    t = t % 2
    if t > 1: t = 2-t
    return Q(0) if t <= Q(1, 3) else Q(1) if t >= Q(2, 3) else 3*t-1
assert phi(Q(1, 3)) == 0 and phi(Q(2, 3)) == 1 and phi(Q(1, 2)) == Q(1, 2)
for z in [Q(j, 60) for j in range(-240, 241)]:
    assert phi(z) == phi(-z) == phi(z+2) and 0 <= phi(z) <= 1
K = 40
for trial in range(200):
    a = [random.randint(0, 1) for _ in range(K)]
    if trial == 0: a = [1]*K
    if trial == 1: a = [0]*K
    for tail in (Q(0), Q(1, 3**K)):      # digits after K all 0, or all 1
        t = sum(Q(2*a[k-1], 3**k) for k in range(1, K+1)) + tail
        assert 0 <= t <= 1
        for m in range(K):
            assert phi(3**m*t) == a[m]
        X = sum(phi(3**(2*n-2)*t)/2**n for n in range(1, K//2+1))
        Y = sum(phi(3**(2*n-1)*t)/2**n for n in range(1, K//2+1))
        assert X == sum(Q(a[2*n-2], 2**n) for n in range(1, K//2+1))
        assert Y == sum(Q(a[2*n-1], 2**n) for n in range(1, K//2+1))
# distinct 0-1 sequences are at sup distance exactly 1
V = list(itertools.product((0, 1), repeat=6))
assert all(max(abs(p-q) for p, q in zip(u, v)) == 1 for u, v in itertools.combinations(V, 2))
print("PASS: Schoenberg curve hits every tested binary target exactly; 0-1 sequences are 1-separated")
