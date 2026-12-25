"""Exact rational verification for IB/2011/P4/q20H (coal transportation problem)."""
from fractions import Fraction

costs = [
    [12, 3, 5, 2],  # factory a
    [4, 11, 2, 6],  # factory b
    [3, 9, 7, 4],   # factory c
]
factories = ["a", "b", "c"]
mines = ["A", "B", "C", "D"]

def solve_transport(demands, supplies):
    m, n = len(demands), len(supplies)
    assert sum(demands) == sum(supplies)
    # Build initial BFS using northwest corner
    rem_d = list(demands)
    rem_s = list(supplies)
    basis = []
    alloc = {}
    i = j = 0
    while i < m and j < n:
        q = min(rem_d[i], rem_s[j])
        basis.append((i, j))
        alloc[(i, j)] = q
        rem_d[i] -= q
        rem_s[j] -= q
        if i == m - 1 and j == n - 1:
            break
        if rem_d[i] == 0 and i + 1 < m:
            i += 1
        else:
            j += 1

    while True:
        # Compute potentials u_i + v_j = c_ij, with u_2 = 0 (factory c)
        u = [None] * m
        v = [None] * n
        u[2] = Fraction(0)
        changed = True
        while changed:
            changed = False
            for r, c in basis:
                if u[r] is not None and v[c] is None:
                    v[c] = Fraction(costs[r][c]) - u[r]
                    changed = True
                elif v[c] is not None and u[r] is None:
                    u[r] = Fraction(costs[r][c]) - v[c]
                    changed = True
        assert all(x is not None for x in u + v)

        # Reduced costs
        rc = {}
        best_enter = None
        best_rc = Fraction(0)
        for r in range(m):
            for c in range(n):
                if (r, c) not in basis:
                    val = Fraction(costs[r][c]) - u[r] - v[c]
                    rc[(r, c)] = val
                    if val < best_rc:
                        best_rc = val
                        best_enter = (r, c)
        if best_enter is None:
            total = sum(alloc[cell] * costs[cell[0]][cell[1]] for cell in basis)
            return total, basis, alloc, u, v, rc

        # Find unique cycle with best_enter
        adj = {}
        for r, c in basis + [best_enter]:
            adj.setdefault(("R", r), []).append(("C", c))
            adj.setdefault(("C", c), []).append(("R", r))
        start = ("R", best_enter[0])
        target = ("C", best_enter[1])
        # BFS/DFS in tree (basis only) from start to target
        tree_adj = {}
        for r, c in basis:
            tree_adj.setdefault(("R", r), []).append(("C", c))
            tree_adj.setdefault(("C", c), []).append(("R", r))
        parent = {start: None}
        stack = [start]
        while stack:
            node = stack.pop()
            if node == target:
                break
            for nxt in tree_adj.get(node, []):
                if nxt not in parent:
                    parent[nxt] = node
                    stack.append(nxt)
        path_nodes = []
        cur = target
        while cur is not None:
            path_nodes.append(cur)
            cur = parent[cur]
        path_nodes.reverse()
        # Cycle edges: best_enter (+) then alternating (-, +, -, ...)
        cycle = [best_enter]
        for k in range(len(path_nodes) - 1):
            a_node, b_node = path_nodes[k], path_nodes[k + 1]
            if a_node[0] == "R":
                cycle.append((a_node[1], b_node[1]))
            else:
                cycle.append((b_node[1], a_node[1]))
        minus_cells = cycle[1::2]
        theta = min(alloc[cell] for cell in minus_cells)
        leave = next(cell for cell in minus_cells if alloc[cell] == theta)
        alloc[best_enter] = Fraction(0)
        for idx, cell in enumerate(cycle):
            if idx % 2 == 0:
                alloc[cell] += theta
            else:
                alloc[cell] -= theta
        basis.append(best_enter)
        basis.remove(leave)
        del alloc[leave]

# Part 1: Original problem
d1 = [Fraction(34), Fraction(21), Fraction(23)]
s1 = [Fraction(20), Fraction(32), Fraction(15), Fraction(11)]
cost1, basis1, alloc1, u1, v1, rc1 = solve_transport(d1, s1)
print("=== Part 1: Original Problem ===")
print(f"Minimal cost: {cost1}")
print("Optimal allocations:")
for r, c in sorted(basis1):
    print(f"  x_{factories[r]}{mines[c]} = {alloc1[(r,c)]} (cost {costs[r][c]})")
print("Potentials (u_c = 0):")
print("  u =", {factories[i]: str(u1[i]) for i in range(3)})
print("  v =", {mines[j]: str(v1[j]) for j in range(4)})
print("Non-basic reduced costs:", {(factories[r], mines[c]): str(val) for (r, c), val in sorted(rc1.items())})
assert cost1 == 232
assert all(val > 0 for val in rc1.values()), "Optimum should be unique!"
dual_obj1 = sum(u1[i]*d1[i] for i in range(3)) + sum(v1[j]*s1[j] for j in range(4))
assert dual_obj1 == cost1

# Part 2: Perturbed problem (d_b = 20.8, s_B = 31.8)
d2 = [Fraction(34), Fraction(208, 10), Fraction(23)]
s2 = [Fraction(20), Fraction(318, 10), Fraction(15), Fraction(11)]
cost2, basis2, alloc2, u2, v2, rc2 = solve_transport(d2, s2)
print("\n=== Part 2: Perturbed Problem ===")
print(f"New minimal cost: {cost2} ({float(cost2)})")
print(f"Decrease in cost: {cost1 - cost2} ({float(cost1 - cost2)})")
print("New optimal allocations:")
for r, c in sorted(basis2):
    print(f"  x_{factories[r]}{mines[c]} = {alloc2[(r,c)]} ({float(alloc2[(r,c)])})")
assert set(basis1) == set(basis2)
assert cost1 - cost2 == Fraction(6, 5)  # 1.2
assert (u1[1] + v1[1]) * Fraction(2, 10) == Fraction(6, 5)
print("ALL CHECKS PASSED")
