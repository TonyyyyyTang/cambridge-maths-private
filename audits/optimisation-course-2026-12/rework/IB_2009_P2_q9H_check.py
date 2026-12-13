"""Audit check for IB/2009/P2/q9H (fresh auditor rework).
Towns: L (left), M (middle), R (right). Plants: A=16 (top left), B=20 (top right),
C=14 (bottom left), D=12 (bottom right). Read from the printed diagram, p.5."""
from itertools import product
from scipy.optimize import linprog
import numpy as np

cap_plant = {"A": 16, "B": 20, "C": 14, "D": 12}
one_way = [("L", "A", 6), ("L", "C", 9), ("M", "A", 7), ("M", "B", 7),
           ("M", "C", 10), ("M", "D", 6), ("R", "B", 11), ("R", "D", 11)]
two_way = [("A", "B", 8), ("A", "C", 12), ("B", "D", 14), ("C", "D", 20)]
towns, plants = ["L", "M", "R"], list(cap_plant)

arcs = list(one_way) + [(u, v, c) for u, v, c in two_way] + [(v, u, c) for u, v, c in two_way]
arcs += [(p, "Sea", cap_plant[p]) for p in plants]
arcs += [("S", t, 1000) for t in towns]          # super-source, unlimited supply
nodes = ["S"] + towns + plants + ["Sea"]
n = len(arcs)

def lp(obj_vec=None, fix_total=None):
    # variables: flow on arcs; conservation at towns and plants
    Aeq, beq = [], []
    for v in towns + plants:
        row = [0]*n
        for k, (a, b, c) in enumerate(arcs):
            if b == v: row[k] += 1
            if a == v: row[k] -= 1
        Aeq.append(row); beq.append(0)
    if fix_total is not None:
        row = [1 if b == "Sea" else 0 for (a, b, c) in arcs]
        Aeq.append(row); beq.append(fix_total)
    if obj_vec is None:
        obj_vec = [-1 if b == "Sea" else 0 for (a, b, c) in arcs]
    return linprog(obj_vec, A_eq=Aeq, b_eq=beq, bounds=[(0, c) for a, b, c in arcs])

r = lp()
print("max flow (LP) =", -r.fun)
assert abs(-r.fun - 62) < 1e-9

# minimum cut by brute force over source-side subsets of towns+plants
best = None
for bits in product([0, 1], repeat=7):
    side = {"S"} | {x for x, b in zip(towns + plants, bits) if b}
    capc = sum(c for a, b, c in arcs if a in side and b not in side)
    if best is None or capc < best[0]:
        best = (capc, sorted(side))
print("min cut capacity =", best[0], "source side", best[1])
assert best[0] == 62

# explicit flow from the rework
flow = {("L","A"):6, ("L","C"):9, ("M","A"):7, ("M","B"):7, ("M","C"):8, ("M","D"):3,
        ("R","B"):11, ("R","D"):11, ("C","A"):3, ("D","B"):2,
        ("A","Sea"):16, ("B","Sea"):20, ("C","Sea"):14, ("D","Sea"):12}
capd = {(a, b): c for a, b, c in arcs}
for e, f in flow.items():
    assert 0 <= f <= capd[e], e
for v in plants:
    inn = sum(f for (a, b), f in flow.items() if b == v)
    out = sum(f for (a, b), f in flow.items() if a == v)
    assert inn == out, v
town_out = {t: sum(f for (a, b), f in flow.items() if a == t) for t in towns}
print("explicit flow valid; town amounts", town_out, "total", sum(town_out.values()))
assert town_out == {"L": 15, "M": 25, "R": 22}

# range of each town's share among maximum flows
for t in towns:
    rng = []
    for sgn in (1, -1):
        obj = [sgn if (a == "S" and b == t) else 0 for (a, b, c) in arcs]
        rr = lp(obj, fix_total=62)
        rng.append(sgn*rr.fun)
    print(f"town {t}: share in a max flow ranges over [{rng[0]:.6g}, {rng[1]:.6g}]")

# feasibility of town share vectors (Gale): s(T) <= min cut from T to Sea
def maxsend(T):
    best = None
    for bits in product([0, 1], repeat=4):
        P = {p for p, b in zip(plants, bits) if b}
        side = set(T) | P
        capc = sum(c for a, b, c in arcs if a in side and b not in side and b != "S" and a != "S")
        best = capc if best is None else min(best, capc)
    return best
for k in range(1, 4):
    from itertools import combinations
    for T in combinations(towns, k):
        print("cut bound for towns", T, ":", maxsend(T))
# verify the claimed share polygon: L in [10,15], R in [17,22], M = 62-L-R in [25,30]
for L in range(10, 16):
    for R in range(17, 23):
        M = 62 - L - R
        feasible = 25 <= M <= 30
        obj = [0]*n
        Aeq_extra = None
        # fix town shares through bounds on S->t arcs
        bnds = [(0, c) for a, b, c in arcs]
        for k, (a, b, c) in enumerate(arcs):
            if a == "S":
                val = {"L": L, "M": M, "R": R}[b]
                bnds[k] = (val, val)
        Aeq, beq = [], []
        for v in towns + plants:
            row = [0]*n
            for k, (a, b, c) in enumerate(arcs):
                if b == v: row[k] += 1
                if a == v: row[k] -= 1
            Aeq.append(row); beq.append(0)
        rr = linprog(obj, A_eq=Aeq, b_eq=beq, bounds=bnds)
        assert (rr.status == 0) == feasible, (L, M, R, rr.status)
print("share set = {L in [10,15], R in [17,22], M = 62-L-R in [25,30]} confirmed on integer grid")

# explicit flows at the two other vertices of the share triangle
def check_flow(flow, expect):
    for e, f in flow.items():
        assert 0 <= f <= capd[e], e
    for v in plants:
        inn = sum(f for (a, b), f in flow.items() if b == v)
        out = sum(f for (a, b), f in flow.items() if a == v)
        assert inn == out, v
    to = {t: sum(f for (a, b), f in flow.items() if a == t) for t in towns}
    assert to == expect, to
    print("vertex flow valid:", to)
sea = {("A","Sea"):16, ("B","Sea"):20, ("C","Sea"):14, ("D","Sea"):12}
check_flow({("L","A"):6, ("L","C"):4, ("M","A"):7, ("M","B"):7, ("M","C"):10, ("M","D"):6,
            ("R","B"):11, ("R","D"):11, ("D","B"):2, ("D","C"):3, ("C","A"):3, **sea},
           {"L": 10, "M": 30, "R": 22})
check_flow({("L","A"):6, ("L","C"):9, ("M","A"):7, ("M","B"):7, ("M","C"):10, ("M","D"):6,
            ("R","B"):11, ("R","D"):6, ("C","A"):5, ("A","B"):2, **sea},
           {"L": 15, "M": 30, "R": 17})
print("ALL CHECKS PASSED")
