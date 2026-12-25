"""Exact verification for IB/2024/P3/q19H (parametric max-flow / min-cut network)."""
from collections import deque
from fractions import Fraction
import itertools

# 10 vertices: s, r, u1 (bottom-left), u2 (inner-left), u3 (upper-mid),
# u4 (lower-mid), u5 (inner-right), u6 (top-right), u7 (bottom-right), t
nodes = ["s", "r", "u1", "u2", "u3", "u4", "u5", "u6", "u7", "t"]
mid_nodes = ["r", "u1", "u2", "u3", "u4", "u5", "u6", "u7"]

def build_edges(x):
    return [
        ("s", "r", x),
        ("s", "u1", Fraction(5)),
        ("r", "u3", Fraction(6)),
        ("r", "u2", Fraction(4)),
        ("u2", "u1", Fraction(6)),
        ("u2", "u3", Fraction(10)),
        ("u1", "u4", Fraction(7)),
        ("u4", "u2", Fraction(2)),
        ("u3", "u6", Fraction(10)),
        ("u3", "u5", Fraction(3)),
        ("u5", "u4", Fraction(3)),
        ("u4", "u7", Fraction(2)),
        ("u5", "u6", Fraction(5)),
        ("u5", "u7", Fraction(1)),
        ("u5", "t", Fraction(8)),
        ("u6", "t", Fraction(6)),
        ("u7", "t", Fraction(4)),
    ]

def edmonds_karp(x):
    edges = build_edges(Fraction(x))
    cap = {u: {} for u in nodes}
    for u, v, c in edges:
        cap[u][v] = cap[u].get(v, Fraction(0)) + c
        cap[v].setdefault(u, Fraction(0))
    flow = {u: {v: Fraction(0) for v in cap[u]} for u in nodes}
    while True:
        parent = {"s": None}
        q = deque(["s"])
        while q and "t" not in parent:
            u = q.popleft()
            for v, c in cap[u].items():
                if v not in parent and c - flow[u][v] > 0:
                    parent[v] = u
                    q.append(v)
        if "t" not in parent:
            break
        b = None
        cur = "t"
        while cur != "s":
            prev = parent[cur]
            rem = cap[prev][cur] - flow[prev][cur]
            b = rem if b is None else min(b, rem)
            cur = prev
        cur = "t"
        while cur != "s":
            prev = parent[cur]
            flow[prev][cur] += b
            flow[cur][prev] -= b
            cur = prev
    val = sum(flow["s"][v] for v in cap["s"])
    return val, set(parent.keys()), flow

# Exhaustively enumerate ALL 2^8 = 256 s-t cuts!
edges_0 = build_edges(Fraction(0))
min_without_r = None
best_cuts_without_r = []
min_with_r = None
best_cuts_with_r = []

for mask in range(1 << len(mid_nodes)):
    S = {"s"} | {mid_nodes[i] for i in range(len(mid_nodes)) if (mask >> i) & 1}
    base_cap = sum(c for u, v, c in edges_0 if u in S and v not in S)
    if "r" not in S:
        # capacity is x + base_cap
        if min_without_r is None or base_cap < min_without_r:
            min_without_r = base_cap
            best_cuts_without_r = [sorted(S)]
        elif base_cap == min_without_r:
            best_cuts_without_r.append(sorted(S))
    else:
        # capacity is constant base_cap
        if min_with_r is None or base_cap < min_with_r:
            min_with_r = base_cap
            best_cuts_with_r = [sorted(S)]
        elif base_cap == min_with_r:
            best_cuts_with_r.append(sorted(S))

print(f"All 256 s-t cuts enumerated:")
print(f"  Min cut with r not in S: x + {min_without_r}, achieved by S = {best_cuts_without_r}")
print(f"  Min cut with r in S:     {min_with_r}, achieved by S = {best_cuts_with_r}")
print(f"  Therefore delta*(x) = min(x + {min_without_r}, {min_with_r})")
assert min_without_r == 4 and min_with_r == 11

# Verify Edmonds-Karp for x in [0, 12] including half-integers
for x in [Fraction(k, 2) for k in range(25)]:
    val, S_res, _ = edmonds_karp(x)
    expected = min(x + 4, Fraction(11))
    assert val == expected, f"Mismatch at x={x}: got {val}, expected {expected}"

# Verify explicit flows for (i) x=4 and (ii) general x >= 0
val4, S4, flow4 = edmonds_karp(4)
print(f"\nPart (i) x=4: max flow = {val4}, residual min cut = {sorted(S4)}")
assert val4 == 8

# Check explicit piecewise flow construction for x in [0, 7] and x >= 7
for x in [Fraction(0), Fraction(2), Fraction(4), Fraction(5), Fraction(13, 2), Fraction(7), Fraction(10)]:
    edges = build_edges(x)
    cap_map = {(u, v): c for u, v, c in edges}
    t = min(x, Fraction(7))
    a1 = min(t, Fraction(4))          # s->r->u3->u6->t
    a2 = min(max(t - 4, Fraction(0)), Fraction(2))  # s->r->u3->u5->t
    a3 = max(t - 6, Fraction(0))      # s->r->u2->u3->u5->t
    paths = [
        (["s", "u1", "u4", "u7", "t"], Fraction(2)),
        (["s", "u1", "u4", "u2", "u3", "u6", "t"], Fraction(2)),
        (["s", "r", "u3", "u6", "t"], a1),
        (["s", "r", "u3", "u5", "t"], a2),
        (["s", "r", "u2", "u3", "u5", "t"], a3),
    ]
    f = {(u, v): Fraction(0) for u, v, _ in edges}
    for p, amt in paths:
        for u, v in zip(p, p[1:]):
            f[(u, v)] += amt
    for e, amt in f.items():
        assert 0 <= amt <= cap_map[e], f"Cap violation at x={x} on {e}: {amt} > {cap_map[e]}"
    total = sum(amt for _, amt in paths)
    assert total == min(x + 4, Fraction(11))
print("Explicit parametric path-flow construction verified for all tested x >= 0.")
print("ALL CHECKS PASSED")
