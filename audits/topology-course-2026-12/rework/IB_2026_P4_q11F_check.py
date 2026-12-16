"""Audit check for IB/2026/P4/q11F (Claude Opus 5.5 fresh auditor).
Builds the grid triangulation K of closed P, checks it is a triangulated
surface with boundary (three boundary circles), counts V,E,F, area; then the
naive doubled image (shows duplicated simplices) and the double of the
barycentric subdivision (a genuine closed orientable surface, chi=-2, genus 2)."""
from fractions import Fraction as Fr
from itertools import combinations
from collections import defaultdict

xs = [Fr(-1), Fr(-5, 8), Fr(-3, 8), Fr(3, 8), Fr(5, 8), Fr(1)]
ys = [Fr(-1), Fr(-1, 8), Fr(1, 8), Fr(1)]
holes = {(1, 1), (3, 1)}  # (column, row) of removed rectangles
tris = []
for i in range(5):
    for j in range(3):
        if (i, j) in holes:
            continue
        a, b, c, d = (xs[i], ys[j]), (xs[i+1], ys[j]), (xs[i+1], ys[j+1]), (xs[i], ys[j+1])
        tris += [frozenset([a, b, c]), frozenset([a, c, d])]
def area(t):
    (x1, y1), (x2, y2), (x3, y3) = t
    return abs((x2-x1)*(y3-y1) - (x3-x1)*(y2-y1)) / 2
A = sum(area(t) for t in tris)
print("area of union of triangles =", A, "; expected 4 - 2*(1/4)^2 =", Fr(4) - 2*Fr(1, 16))
# every grid edge length check: no vertex lies inside an edge (grid edges are between consecutive grid points)
V = set().union(*tris)
E = set(frozenset(e) for t in tris for e in combinations(t, 2))
F = set(tris)
print("V, E, F =", len(V), len(E), len(F), " chi =", len(V)-len(E)+len(F))
for e in E:  # no vertex strictly inside a segment
    p, q = tuple(e)
    for v in V:
        if v in e: continue
        cross = (q[0]-p[0])*(v[1]-p[1]) - (q[1]-p[1])*(v[0]-p[0])
        if cross == 0 and min(p[0],q[0]) <= v[0] <= max(p[0],q[0]) and min(p[1],q[1]) <= v[1] <= max(p[1],q[1]):
            raise SystemExit("vertex inside edge")
edge_tris = defaultdict(list)
for t in F:
    for e in combinations(t, 2):
        edge_tris[frozenset(e)].append(t)
assert all(len(v) in (1, 2) for v in edge_tris.values())
bdry = [e for e, v in edge_tris.items() if len(v) == 1]
bV = set().union(*bdry)
print("boundary edges:", len(bdry), "boundary vertices:", len(bV), "interior vertices:", len(V - bV))
# boundary components
adj = defaultdict(set)
for e in bdry:
    p, q = tuple(e); adj[p].add(q); adj[q].add(p)
assert all(len(adj[v]) == 2 for v in bV)
seen, comps = set(), []
for v in bV:
    if v in seen: continue
    stack, comp = [v], set()
    while stack:
        w = stack.pop()
        if w in comp: continue
        comp.add(w); stack += list(adj[w])
    seen |= comp; comps.append(len(comp))
print("boundary circles (vertex counts):", sorted(comps))
# triangles / interior edges with all vertices on the boundary
allb_tri = [t for t in F if t <= bV]
allb_edge = [e for e in E if e <= bV and len(edge_tris[e]) == 2]
print("triangles with all vertices on dP:", len(allb_tri), "; interior edges joining dP points:", len(allb_edge))
# naive double
Vd = len(bV) + 2*len(V - bV)
Ed = len(bdry) + 2*(len(E) - len(bdry))
Fd = 2*len(F)
print("naive image in D: V,E,F =", Vd, Ed, Fd, " V-E+F =", Vd-Ed+Fd,
      "; distinct 2-cells with equal vertex sets:", len(allb_tri), "pairs")

# barycentric subdivision of K as abstract complex; simplices = frozensets of vertices
simp = set()
for t in F:
    for k in (1, 2, 3):
        for s in combinations(sorted(t), k):
            simp.add(frozenset(s))
Lsimp = set(s for s in simp if (len(s) == 1 and s <= bV) or (len(s) == 2 and s in set(bdry)))
def chains(maxlen):
    out = []
    ss = sorted(simp, key=len)
    def rec(ch):
        out.append(tuple(ch))
        for s in ss:
            if len(s) > len(ch[-1]) and ch[-1] < s:
                rec(ch + [s])
    for s in ss:
        rec([s])
    return out
ch = chains(3)
sdV = set(simp)
sdE = set(frozenset(c) for c in ch if len(c) == 2)
sdF = set(frozenset(c) for c in ch if len(c) == 3)
print("sd K: V,E,F =", len(sdV), len(sdE), len(sdF), " chi =", len(sdV)-len(sdE)+len(sdF))
# full subcomplex check: any sd-simplex with all vertices in L lies in sd L (automatic: chains of L-simplices)
# double: vertex (j, s) with identification for s in L
def lab(j, s): return ('L', s) if s in Lsimp else (j, s)
DV, DE, DF = set(), set(), set()
for j in (0, 1):
    DV |= {lab(j, s) for s in sdV}
    DE |= {frozenset(lab(j, s) for s in e) for e in sdE}
    DF |= {frozenset(lab(j, s) for s in f) for f in sdF}
assert len(DF) == 2*len(sdF), "duplicate triangles in double of sd K"
chiD = len(DV)-len(DE)+len(DF)
print("double of sd K: V,E,F =", len(DV), len(DE), len(DF), " chi =", chiD)
# closed surface check: every edge in exactly 2 triangles, vertex links are single cycles
et = defaultdict(int)
for f in DF:
    for e in combinations(f, 2): et[frozenset(e)] += 1
assert set(et.values()) == {2} and set(et) == DE
for v in DV:
    link = [f - {v} for f in DF if v in f]
    g = defaultdict(set)
    for e in link:
        a, b = tuple(e); g[a].add(b); g[b].add(a)
    assert all(len(n) == 2 for n in g.values())
    start = next(iter(g)); comp, st = set(), [start]
    while st:
        w = st.pop()
        if w in comp: continue
        comp.add(w); st += list(g[w])
    assert comp == set(g), "link not connected"
# connectivity + orientability via consistent orientation propagation
Fl = list(DF); idx = {f: i for i, f in enumerate(Fl)}
order = {}
key = lambda v: repr(v)
def oriented_edges(f, sign):
    a, b, c = sorted(f, key=key)
    cyc = [(a, b), (b, c), (c, a)] if sign > 0 else [(b, a), (c, b), (a, c)]
    return cyc
efaces = defaultdict(list)
for f in Fl:
    for e in combinations(f, 2): efaces[frozenset(e)].append(f)
orient = {Fl[0]: 1}; st = [Fl[0]]; ok = True
while st:
    f = st.pop()
    for (u, v) in oriented_edges(f, orient[f]):
        g = [h for h in efaces[frozenset((u, v))] if h != f][0]
        need = 1 if (v, u) in oriented_edges(g, 1) else -1
        if g in orient:
            ok &= orient[g] == need
        else:
            orient[g] = need; st.append(g)
print("double connected:", len(orient) == len(Fl), " orientable:", ok, " genus k = (2-chi)/2 =", Fr(2-chiD, 2))
