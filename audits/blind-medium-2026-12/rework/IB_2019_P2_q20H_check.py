"""Exact expected hitting times on the three-arm graph by linear solve, compared with formulas."""
import sympy as sp
def hit(n, target):
    V = [('B', 0)] + [(a, i) for a in 'ACD' for i in range(1, n+1)]   # distance i from B
    nb = {v: [] for v in V}
    for a in 'ACD':
        prev = ('B', 0)
        for i in range(1, n+1):
            nb[prev].append((a, i)); nb[(a, i)].append(prev); prev = (a, i)
    ix = {v: k for k, v in enumerate(V)}; M = sp.eye(len(V)); b = sp.ones(len(V), 1)
    for v in V:
        if v == target: b[ix[v]] = 0; continue
        for w in nb[v]: M[ix[v], ix[w]] -= sp.Rational(1, len(nb[v]))
    s = M.LUsolve(b); return {v: s[ix[v]] for v in V}, nb
for n in range(1, 8):
    A, B = ('A', n), ('B', 0)
    hB, nb = hit(n, B); hE, _ = hit(n, ('C', 1)); hC, _ = hit(n, ('C', n))
    L = 1 + sum(hB[w] for w in nb[B])/sp.Integer(3)
    assert L == 2*n and hB[A] == n**2 and hE[B] == 4*n+1 and hE[A] == n**2+4*n+1 and hC[A] == 6*n**2
    for i in range(n):
        h, _ = hit(n, ('C', i+1)); src = B if i == 0 else ('C', i)
        assert h[src] == 4*n+1+2*i
print("PASS n=1..7: B: n^2, L=2n, x=4n+1, E: n^2+4n+1, x_i=4n+1+2i, C: 6n^2")
