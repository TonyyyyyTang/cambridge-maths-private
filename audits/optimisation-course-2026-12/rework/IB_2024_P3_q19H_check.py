"""Audit check for IB/2024/P3/q19H (max flow with variable capacity x on s->r).
Vertex labels (auditor's own): A top-centre, B top-right, C left-centre,
D right-centre, E bottom-left, F bottom-centre, G bottom-right.
Edges read from the printed figure (page 13, rendered at 400 dpi)."""
from fractions import Fraction as Fr
import itertools
import sympy as sp

def edges(x):
    return {('s','r'): x, ('s','E'): 5, ('r','A'): 6, ('r','C'): 4,
            ('C','A'): 10, ('C','E'): 6, ('E','F'): 7, ('F','C'): 2,
            ('A','B'): 10, ('A','D'): 3, ('D','B'): 5, ('D','t'): 8,
            ('D','F'): 3, ('D','G'): 1, ('F','G'): 2, ('B','t'): 6, ('G','t'): 4}
V = ['s','r','A','B','C','D','E','F','G','t']
inner = [v for v in V if v not in ('s','t')]

def maxflow(cap):
    # Edmonds-Karp with exact arithmetic
    res = {}
    for (a,b),c in cap.items():
        res[(a,b)] = res.get((a,b),0) + c
        res.setdefault((b,a),0)
    flow = 0
    while True:
        par = {'s': None}; q = ['s']
        while q and 't' not in par:
            a = q.pop(0)
            for (u,w),c in res.items():
                if u == a and c > 0 and w not in par:
                    par[w] = a; q.append(w)
        if 't' not in par:
            return flow, set(par)
        path = []; w = 't'
        while par[w] is not None:
            path.append((par[w], w)); w = par[w]
        th = min(res[e] for e in path)
        for (a,b) in path:
            res[(a,b)] -= th; res[(b,a)] += th
        flow += th

def cuts(cap):
    out = []
    for k in range(len(inner)+1):
        for sub in itertools.combinations(inner, k):
            S = {'s', *sub}
            out.append((sum(c for (a,b),c in cap.items() if a in S and b not in S), frozenset(S)))
    return out

# (b)(i) x = 4
cap = edges(Fr(4))
f, S = maxflow(cap)
print("x=4: max flow =", f, " reachable set in final residual graph =", sorted(S))
mc = min(cuts(cap), key=lambda t: t[0])
print("x=4: min cut over all 256 cuts =", mc[0])
print("cut {s,E,F} capacity:", sum(c for (a,b),c in cap.items() if a in {'s','E','F'} and b not in {'s','E','F'}))
# explicit flow of value 8
fl = {('s','E'):4, ('E','F'):4, ('F','G'):2, ('G','t'):2, ('F','C'):2, ('C','A'):2,
      ('s','r'):4, ('r','A'):4, ('A','B'):6, ('B','t'):6}
assert all(0 <= fl[e] <= cap[e] for e in fl)
for v in inner:
    assert sum(val for (a,b),val in fl.items() if b == v) == sum(val for (a,b),val in fl.items() if a == v), v
print("explicit x=4 flow value:", sum(val for (a,b),val in fl.items() if a == 's'))
assert f == 8 == mc[0]

# (b)(ii) symbolic lower envelope of all cut capacities (each is a + b x)
x = sp.symbols('x', nonnegative=True)
capx = edges(x)
forms = sorted({sp.expand(c) for c, S in cuts(capx)}, key=str)
print("distinct cut capacities:", forms)
# lower envelope on [0, oo): check min(x+4, 11)
claimed = sp.Min(x + 4, 11)
for form in forms:
    a = form.subs(x, 0); b = sp.diff(form, x)
    # form >= x+4 or form >= 11 for all x >= 0 ; affine so check endpoints/slope
    ok = (b >= 1 and a >= 4) or (b >= 0 and a >= 11) or (b == 1 and a >= 4)
    if not ok:
        # check form >= min(x+4,11) on [0,7] and [7,oo)
        ok = (a >= 4 and a + 7*b >= 11 and b >= 0)
    assert ok, form
# numerical cross-check against Edmonds-Karp on a grid of rational x
for k in range(0, 61):
    xv = Fr(k, 4)
    fv, _ = maxflow(edges(xv))
    assert fv == min(xv + 4, 11), (xv, fv)
print("Edmonds-Karp agrees with delta*(x) = min(x+4, 11) for x = 0, 1/4, ..., 15")
# explicit flows for 4 <= x <= 7 and x >= 7
for xv in [Fr(0), Fr(2), Fr(4), Fr(11,2), Fr(7), Fr(10)]:
    cap = edges(xv)
    a = min(xv, 4); b = min(max(xv - 4, 0), 3)
    fl = {('s','E'):4, ('E','F'):4, ('F','G'):2, ('G','t'):2, ('F','C'):2, ('C','A'):2+b,
          ('s','r'):a+b, ('r','A'):a, ('A','B'):2+a, ('B','t'):2+a,
          ('r','C'):b, ('A','D'):b, ('D','t'):b}
    assert all(0 <= fl[e] <= cap[e] for e in fl), xv
    for v in inner:
        assert sum(val for (p,q),val in fl.items() if q == v) == sum(val for (p,q),val in fl.items() if p == v)
    assert sum(val for (p,q),val in fl.items() if p == 's') == min(xv + 4, 11)
print("explicit parametric flows feasible with value min(x+4,11)")
S11 = {'s','r','A','B','C','E','F'}
print("cut", sorted(S11), "capacity:", sum(c for (a,b),c in capx.items() if a in S11 and b not in S11))
print("ALL CHECKS PASSED")
