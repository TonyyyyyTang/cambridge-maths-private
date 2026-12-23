"""Brute-force orders of GL_2(F_p), SL_2(F_p), and all determinant fibres."""
from collections import Counter
from itertools import product

for p in (2, 3, 5, 7, 11, 13):
    dets = Counter((a*d - b*c) % p for a, b, c, d in product(range(p), repeat=4))
    gl = sum(n for t, n in dets.items() if t)
    sl = dets[1]
    assert gl == (p**2 - 1)*(p**2 - p)
    assert sl == p*(p**2 - 1) == gl // (p - 1)
    assert all(dets[t] == sl for t in range(1, p))
    print(f"p={p}: |GL2|={gl}, |SL2|={sl}, all nonzero det fibres equal")
print("ok")
