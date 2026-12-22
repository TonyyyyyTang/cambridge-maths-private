"""Blind audit check, IB/2007/P1/q2A: angle excess = area, and the Euler count."""
import numpy as np
from collections import defaultdict
from scipy.spatial import ConvexHull
from scipy.integrate import dblquad

rng = np.random.default_rng(20261222)
unit = lambda v: v / np.linalg.norm(v)

def angle(p, q, r):
    """Spherical angle at p between the minor arcs pq and pr."""
    u, w = unit(q - (q @ p) * p), unit(r - (r @ p) * p)
    return np.arccos(np.clip(u @ w, -1, 1))

def area_integral(A, B, C):
    """Area of the radial projection of flat triangle ABC, by direct integration
    (solid angle |det(A,B,C)| / |A+s(B-A)+t(C-A)|^3): no angles used."""
    d = abs(np.linalg.det(np.array([A, B, C])))
    f = lambda t, s: d / np.linalg.norm(A + s * (B - A) + t * (C - A)) ** 3
    return dblquad(f, 0, 1, 0, lambda s: 1 - s, epsabs=1e-10, epsrel=1e-10)[0]

worst, done = 0, 0
while done < 25:                       # 1. triangle theorem against direct integration
    A, B, C = rng.normal(size=(3, 3))
    if abs(np.linalg.det(np.array([unit(A), unit(B), unit(C)]))) < 0.15:
        continue
    a, b, c = map(unit, (A, B, C))
    exc = angle(a, b, c) + angle(b, c, a) + angle(c, a, b) - np.pi
    worst = max(worst, abs(exc - area_integral(a, b, c))); done += 1
assert worst < 1e-7
print(f"triangle area = angle excess: 25 random triangles, max error {worst:.1e}")

def faces_of(P):
    """Genuine faces: merge coplanar hull triangles, order vertices cyclically."""
    h = ConvexHull(P); g = defaultdict(set)
    for s, e in zip(h.simplices, h.equations):
        g[tuple(np.round(e, 7) + 0.0)].update(s.tolist())
    out = []
    for e, vs in g.items():
        n = np.array(e[:3]); vs = list(vs); c = P[vs].mean(0)
        u = unit(P[vs[0]] - c); w = np.cross(n, u)
        out.append(sorted(vs, key=lambda i: np.arctan2((P[i] - c) @ w, (P[i] - c) @ u)))
    return out

phi = (1 + 5 ** .5) / 2
cube = np.array([[x, y, z] for x in (-1, 1) for y in (-1, 1) for z in (-1, 1)], float)
prism = np.array([[np.cos(2*np.pi*k/7), np.sin(2*np.pi*k/7), z] for k in range(7) for z in (-1, 1)])
pyr = np.array([[np.cos(2*np.pi*k/5), np.sin(2*np.pi*k/5), 0] for k in range(5)] + [[.1, .2, 1.5]])
dod = np.array(list(cube) + [q for a in (-1, 1) for b in (-1, 1) for q in
      ([0, a/phi, b*phi], [a/phi, b*phi, 0], [a*phi, 0, b/phi])])
for name, P in [("cube", cube), ("7-prism", prism), ("5-pyramid", pyr), ("dodecahedron", dod),
                ("random hull", rng.normal(size=(30, 3)))]:
    fs = faces_of(P)
    lam = rng.dirichlet(np.ones(len(P))); O = lam @ P          # arbitrary interior point
    Q = np.array([unit(p - O) for p in P])
    edges = defaultdict(int); at = defaultdict(float); total = 0
    for f in fs:
        n = len(f); s = 0
        for k in range(n):
            i, j, l = f[k-1], f[k], f[(k+1) % n]
            edges[frozenset((j, l))] += 1
            t = angle(Q[j], Q[i], Q[l]); at[j] += t; s += t
        ar = s - (n - 2) * np.pi
        tri = sum(sum(angle(Q[x], Q[y], Q[z]) for x, y, z in
                  ((f[0], f[k], f[k+1]), (f[k], f[k+1], f[0]), (f[k+1], f[0], f[k]))) - np.pi
                  for k in range(1, n - 1))
        assert abs(ar - tri) < 1e-6 and ar > 0
        total += ar
    F, E, V = len(fs), len(edges), len(at)
    assert set(edges.values()) == {2} and sum(map(len, fs)) == 2 * E
    assert all(abs(t - 2 * np.pi) < 1e-6 for t in at.values())
    assert abs(total - 4 * np.pi) < 1e-6 and F - E + V == 2
    print(f"{name}: F={F} E={E} V={V}, F-E+V={F-E+V}; vertex sums 2pi; total area/4pi={total/(4*np.pi):.10f}")
print("ALL PASS")
