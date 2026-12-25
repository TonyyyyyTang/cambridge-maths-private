"""Exact verification for IB/2006/P2/q9C (max-flow / min-cut on 5x5 grid)."""
from collections import deque

nodes = [(i, j) for i in range(5) for j in range(5)]
cap = {u: {} for u in nodes}
for u in nodes:
    for v in nodes:
        if abs(u[0] - v[0]) + abs(u[1] - v[1]) == 1:
            cap[u][v] = max(abs(u[0] - u[1]), abs(v[0] - v[1]))

source = (0, 3)
sink = (3, 0)

# Edmonds-Karp max-flow
flow = {u: {v: 0 for v in cap[u]} for u in nodes}
while True:
    parent = {source: None}
    q = deque([source])
    while q and sink not in parent:
        u = q.popleft()
        for v in cap[u]:
            if v not in parent and cap[u][v] - flow[u][v] > 0:
                parent[v] = u
                q.append(v)
    if sink not in parent:
        break
    # Find bottleneck
    b = 10**9
    cur = sink
    while cur != source:
        prev = parent[cur]
        b = min(b, cap[prev][cur] - flow[prev][cur])
        cur = prev
    cur = sink
    while cur != source:
        prev = parent[cur]
        flow[prev][cur] += b
        flow[cur][prev] -= b
        cur = prev

max_flow_val = sum(flow[source][v] for v in cap[source])
print(f"Edmonds-Karp max flow value: {max_flow_val}")

# Reachable set S in residual graph gives a minimum cut
S_res = set(parent.keys())
cut_cap = sum(cap[u][v] for u in S_res for v in cap[u] if v not in S_res)
print(f"Residual min-cut size |S|={len(S_res)}, capacity = {cut_cap}")
print("S_res =", sorted(S_res))

# Check diagonal cut S_diag = {(i, j) : j > i}
S_diag = {(i, j) for i, j in nodes if j > i}
diag_cap = sum(cap[u][v] for u in S_diag for v in cap[u] if v not in S_diag)
print(f"Diagonal cut S_diag = {{(i,j): j > i}} capacity = {diag_cap}")

# Construct an explicit, clean, human-readable maximal flow of value 8 using 8 unit paths!
# Let's check if we can decompose into simple paths from (0,3) to (3,0)
paths = [
    # 3 units via (0,3) -> (0,2)
    [(0,3), (0,2), (0,1), (0,0), (1,0), (2,0), (3,0)],              # crosses (0,1)->(0,0)
    [(0,3), (0,2), (0,1), (1,1), (1,0), (2,0), (3,0)],              # crosses (0,1)->(1,1)
    [(0,3), (0,2), (1,2), (1,1), (2,1), (2,0), (3,0)],              # crosses (1,2)->(1,1)
    # 3 units via (0,3) -> (1,3)
    [(0,3), (1,3), (1,2), (2,2), (2,1), (3,1), (3,0)],              # crosses (1,2)->(2,2)
    [(0,3), (1,3), (2,3), (2,2), (3,2), (3,1), (3,0)],              # crosses (2,3)->(2,2)
    [(0,3), (1,3), (2,3), (3,3), (3,2), (3,1), (3,0)],              # crosses (2,3)->(3,3)
    # 2 units via (0,3) -> (0,4) -> (1,4) -> (2,4) -> (3,4)
    [(0,3), (0,4), (1,4), (2,4), (3,4), (3,3), (4,3), (4,2), (4,1), (4,0), (3,0)], # crosses (3,4)->(3,3)
    [(0,3), (0,4), (1,4), (2,4), (3,4), (4,4), (4,3), (4,2), (4,1), (4,0), (3,0)], # crosses (3,4)->(4,4)
]

explicit_flow = {u: {v: 0 for v in cap[u]} for u in nodes}
for idx, p in enumerate(paths, 1):
    for a, b in zip(p, p[1:]):
        assert b in cap[a], f"Invalid edge {a}->{b} in path {idx}"
        explicit_flow[a][b] += 1

# Verify capacity constraints and flow conservation for explicit_flow
for u in nodes:
    for v in cap[u]:
        f = explicit_flow[u][v]
        assert 0 <= f <= cap[u][v], f"Capacity violated on {u}->{v}: flow={f}, cap={cap[u][v]}"
for u in nodes:
    out_f = sum(explicit_flow[u][v] for v in cap[u])
    in_f = sum(explicit_flow[v][u] for v in cap[u])
    if u == source:
        assert out_f - in_f == 8
    elif u == sink:
        assert in_f - out_f == 8
    else:
        assert out_f == in_f, f"Conservation violated at {u}: in={in_f}, out={out_f}"

print("\nExplicit 8-path unit flow verified! Non-zero edge flows:")
for u in sorted(nodes):
    for v in sorted(cap[u]):
        if explicit_flow[u][v] > 0:
            print(f"  {u} -> {v}: flow = {explicit_flow[u][v]} / cap = {cap[u][v]}")
assert max_flow_val == diag_cap == 8
print("ALL CHECKS PASSED")
