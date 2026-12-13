"""Blind audit check for IB/2007/P1/q8C (max-flow min-cut). Claude Opus 5.5 fresh auditor.
Numerical sanity check of the theorem: on random networks, (i) LP max flow equals brute-force
min cut capacity; (ii) the augmenting-path algorithm from the proof ends with a flow whose
reachable set S is a cut with C(S) equal to the flow value, saturated forward / empty backward edges."""
from itertools import combinations
from fractions import Fraction as F
import random
import numpy as np
from scipy.optimize import linprog

def lp_maxflow(n, edges, s, t):
    m = len(edges)
    c = np.zeros(m)
    for k, (i, j, cap) in enumerate(edges):
        if i == s: c[k] -= 1
        if j == s: c[k] += 1
    Aeq, beq = [], []
    for v in range(n):
        if v in (s, t): continue
        row = np.zeros(m)
        for k, (i, j, cap) in enumerate(edges):
            if i == v: row[k] += 1
            if j == v: row[k] -= 1
        Aeq.append(row); beq.append(0)
    r = linprog(c, A_eq=np.array(Aeq) if Aeq else None, b_eq=beq if beq else None,
                bounds=[(0, cap) for (_, _, cap) in edges], method="highs")
    return -r.fun

def min_cut(n, edges, s, t):
    others = [v for v in range(n) if v not in (s, t)]
    best = None
    for r in range(len(others) + 1):
        for sub in combinations(others, r):
            S = set(sub) | {s}
            cap = sum(c for i, j, c in edges if i in S and j not in S)
            best = cap if best is None or cap < best else best
    return best

def ford_fulkerson(n, edges, s, t):
    x = [F(0)] * len(edges)
    while True:
        # BFS in residual graph
        parent = {s: None}; queue = [s]
        while queue:
            u = queue.pop(0)
            for k, (i, j, c) in enumerate(edges):
                if i == u and j not in parent and x[k] < c:
                    parent[j] = (k, +1); queue.append(j)
                if j == u and i not in parent and x[k] > 0:
                    parent[i] = (k, -1); queue.append(i)
        if t not in parent:
            S = set(parent)
            val = sum(x[k] for k, (i, j, c) in enumerate(edges) if i == s) - \
                  sum(x[k] for k, (i, j, c) in enumerate(edges) if j == s)
            cap = sum(c for i, j, c in edges if i in S and j not in S)
            fwd_sat = all(x[k] == c for k, (i, j, c) in enumerate(edges) if i in S and j not in S)
            bwd_zero = all(x[k] == 0 for k, (i, j, c) in enumerate(edges) if j in S and i not in S)
            return val, cap, fwd_sat, bwd_zero
        # augment
        path = []; v = t
        while parent[v] is not None:
            k, d = parent[v]; path.append((k, d))
            v = edges[k][0] if d == +1 else edges[k][1]
        eps = min((edges[k][2] - x[k]) if d == +1 else x[k] for k, d in path)
        for k, d in path:
            x[k] += eps * d

random.seed(1)
trials, ok = 300, 0
for _ in range(trials):
    n = random.randint(2, 7)
    edges = []
    for i in range(n):
        for j in range(n):
            if i != j and random.random() < 0.45:
                edges.append((i, j, F(random.randint(0, 12), random.choice([1, 2, 3]))))
    s, t = 0, n - 1
    mc = min_cut(n, edges, s, t)
    lp = lp_maxflow(n, edges, s, t) if edges else 0.0
    ffv, ffc, fs, bz = ford_fulkerson(n, edges, s, t)
    if abs(lp - float(mc)) < 1e-7 and ffv == mc == ffc and fs and bz:
        ok += 1
    else:
        print("MISMATCH", n, edges, mc, lp, ffv, ffc, fs, bz)
print(f"{ok}/{trials} random networks: LP max flow = brute-force min cut = FF value = C(S_reachable); "
      "forward cut edges saturated, backward cut edges empty")
