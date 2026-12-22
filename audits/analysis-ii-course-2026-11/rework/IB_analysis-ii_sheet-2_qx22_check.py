"""Finite instances of the theorem, the orbit identity, and failure without compactness."""
from fractions import Fraction as F
from itertools import product
import random

random.seed(22)
found = 0
nontrivial = 0
for _ in range(200):
    m = random.randint(1, 5)
    # distances from {1,2}: always a metric, with many symmetries
    d = [[0] * m for _ in range(m)]
    for i in range(m):
        for j in range(i):
            d[i][j] = d[j][i] = random.choice((1, 2))
    for f in product(range(m), repeat=m):
        if all(d[f[i]][f[j]] == d[i][j] for i in range(m) for j in range(m)):
            assert sorted(f) == list(range(m))
            found += 1
            nontrivial += f != tuple(range(m))
assert found > 200 and nontrivial > 0

# Non-compact X = [0,oo), f(t) = t+1: isometry, 0 not in the image, dist(0, f(X)) = 1,
# and the orbit of 0 is 1-separated, exactly the obstruction used in the proof.
orbit = [F(0)]
for _ in range(60):
    orbit.append(orbit[-1] + 1)
assert all(abs(orbit[m] - orbit[n]) == abs(orbit[0] - orbit[n - m]) >= 1
           for m in range(60) for n in range(m + 1, 61))
print(f"PASS {found} isometric self-maps of finite spaces all bijective; [0,oo) shift shows compactness is needed")
