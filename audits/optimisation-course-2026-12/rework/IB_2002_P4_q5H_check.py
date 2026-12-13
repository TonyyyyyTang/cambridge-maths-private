"""Blind audit check for IB/2002/P4/q5H (max flow / min cut).
Random small networks: Ford-Fulkerson by augmenting paths (as in the proof, exact integers),
brute-force min cut over all s-t cuts, and the cut S of vertices reachable by augmenting paths
at termination must be a minimum cut with saturated forward / empty backward edges."""
import itertools, random
from collections import deque

def max_flow(n, cap, s, t):
    x = [[0]*n for _ in range(n)]
    while True:
        # BFS over augmenting-path steps: forward if x<c, backward if x>0
        prev = {s: None}; q = deque([s])
        while q:
            i = q.popleft()
            for j in range(n):
                if j in prev: continue
                if x[i][j] < cap[i][j]: prev[j] = (i, +1); q.append(j)
                elif x[j][i] > 0: prev[j] = (i, -1); q.append(j)
        if t not in prev:
            v = sum(x[s][j] - x[j][s] for j in range(n))
            return v, x, set(prev)
        path = []; j = t
        while j != s:
            i, d = prev[j]; path.append((i, j, d)); j = i
        delta = min(cap[i][j] - x[i][j] if d > 0 else x[j][i] for i, j, d in path)
        assert delta > 0
        for i, j, d in path:
            if d > 0: x[i][j] += delta
            else: x[j][i] -= delta

random.seed(2002)
trials = 0
for _ in range(400):
    n = random.randint(2, 7); s, t = 0, n-1
    cap = [[(random.randint(0, 9) if i != j and random.random() < 0.5 else 0) for j in range(n)] for i in range(n)]
    v, x, S = max_flow(n, cap, s, t)
    # feasibility and conservation
    for i in range(n):
        for j in range(n): assert 0 <= x[i][j] <= cap[i][j]
        net = sum(x[i][j] - x[j][i] for j in range(n))
        assert net == (v if i == s else -v if i == t else 0)
    others = list(range(1, n-1))
    best = None
    for r in range(len(others)+1):
        for sub in itertools.combinations(others, r):
            C = set(sub) | {s}
            capC = sum(cap[i][j] for i in C for j in range(n) if j not in C)
            # weak duality: flow across cut equals v
            across = sum(x[i][j] - x[j][i] for i in C for j in range(n) if j not in C)
            assert across == v and v <= capC
            best = capC if best is None else min(best, capC)
    capS = sum(cap[i][j] for i in S for j in range(n) if j not in S)
    assert s in S and t not in S and capS == v == best
    for i in S:
        for j in range(n):
            if j not in S: assert x[i][j] == cap[i][j] and x[j][i] == 0
    trials += 1
print(f"{trials} random networks: max flow = min cut, reachable-set cut is minimal, weak duality holds: OK")
