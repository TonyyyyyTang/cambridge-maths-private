"""Exact rational verification for IB/2002/P3/q15H (two-phase simplex)."""
from fractions import Fraction
import itertools

# Maximise -2x1 + 3x2
# s.t. x1 - x2 >= 1
#     4x1 - x2 >= 10
#           x2 <= 6
#     x1, x2 >= 0

def pivot(tab, r, c):
    pv = tab[r][c]
    tab[r] = [v / pv for v in tab[r]]
    for i in range(len(tab)):
        if i != r and tab[i][c] != 0:
            f = tab[i][c]
            tab[i] = [tab[i][j] - f * tab[r][j] for j in range(len(tab[0]))]

def show_tab(title, tab, basis, var_names):
    print(f"\n--- {title} ---")
    print("Vars:", var_names + ["RHS"])
    for i, b in enumerate(basis):
        print(f"  {b:>2}: {[str(v) for v in tab[i]]}")
    print(f" Obj: {[str(v) for v in tab[-1]]}")

# Standard form:
#  x1 - x2 - z1           + a1      = 1
# 4x1 - x2      - z2           + a2 = 10
#       x2           + z3           = 6
# Phase I: maximise -a1 - a2 = -11 + 5x1 - 2x2 - z1 - z2
# Store objective row as [-c_j, ..., current_obj_val]
var_names = ["x1", "x2", "z1", "z2", "z3", "a1", "a2"]
tab1 = [
    [Fraction(1), Fraction(-1), Fraction(-1), Fraction(0), Fraction(0), Fraction(1), Fraction(0), Fraction(1)],
    [Fraction(4), Fraction(-1), Fraction(0), Fraction(-1), Fraction(0), Fraction(0), Fraction(1), Fraction(10)],
    [Fraction(0), Fraction(1), Fraction(0), Fraction(0), Fraction(1), Fraction(0), Fraction(0), Fraction(6)],
    [Fraction(-5), Fraction(2), Fraction(1), Fraction(1), Fraction(0), Fraction(0), Fraction(0), Fraction(-11)],
]
basis = ["a1", "a2", "z3"]
show_tab("Phase I initial", tab1, basis, var_names)

# Pivot 1: x1 enters (col 0), a1 leaves (row 0, ratio 1/1=1 < 10/4)
pivot(tab1, 0, 0)
basis[0] = "x1"
show_tab("Phase I after pivot 1 (x1 enters, a1 leaves)", tab1, basis, var_names)

# Pivot 2: z1 enters (col 2, most negative -4), a2 leaves (row 1, ratio 6/4=3/2)
pivot(tab1, 1, 2)
basis[1] = "z1"
show_tab("Phase I after pivot 2 (z1 enters, a2 leaves)", tab1, basis, var_names)
assert tab1[3][-1] == 0
assert all(tab1[3][j] >= 0 for j in range(7))

# Phase II: drop a1, a2; maximise P = -2x1 + 3x2 => initial obj row [2, -3, 0, 0, 0, 0]
var_names2 = ["x1", "x2", "z1", "z2", "z3"]
tab2 = [row[:5] + [row[7]] for row in tab1[:3]]
obj2 = [Fraction(2), Fraction(-3), Fraction(0), Fraction(0), Fraction(0), Fraction(0)]
# Eliminate basic x1 (row 0, col 0)
f = obj2[0]
obj2 = [obj2[j] - f * tab2[0][j] for j in range(6)]
tab2.append(obj2)
show_tab("Phase II initial", tab2, basis, var_names2)

# Pivot 1: x2 enters (col 1, -5/2), z1 leaves (row 1, ratio (3/2)/(3/4)=2 < 6)
pivot(tab2, 1, 1)
basis[1] = "x2"
show_tab("Phase II after pivot 1 (x2 enters, z1 leaves)", tab2, basis, var_names2)

# Pivot 2: z2 enters (col 3, -1/3), z3 leaves (row 2, ratio 4/(1/3)=12)
pivot(tab2, 2, 3)
basis[2] = "z2"
show_tab("Phase II optimal (z2 enters, z3 leaves)", tab2, basis, var_names2)

assert all(tab2[3][j] >= 0 for j in range(5))
sol = {b: tab2[i][-1] for i, b in enumerate(basis)}
x1, x2 = sol.get("x1", Fraction(0)), sol.get("x2", Fraction(0))
opt_val = tab2[3][-1]
print(f"\nSimplex optimal solution: (x1, x2) = ({x1}, {x2}), value = {opt_val}")
assert (x1, x2) == (7, 6) and opt_val == 4

# Independent vertex enumeration check
# Note feasible region is unbounded in +x1 direction, where objective decreases (-2x1)
lines = [
    (Fraction(1), Fraction(-1), Fraction(1)),   # x1 - x2 = 1
    (Fraction(4), Fraction(-1), Fraction(10)),  # 4x1 - x2 = 10
    (Fraction(0), Fraction(1), Fraction(6)),    # x2 = 6
    (Fraction(1), Fraction(0), Fraction(0)),    # x1 = 0
    (Fraction(0), Fraction(1), Fraction(0)),    # x2 = 0
]
verts = []
for (a1, b1, c1), (a2, b2, c2) in itertools.combinations(lines, 2):
    det = a1*b2 - a2*b1
    if det == 0:
        continue
    vx = (c1*b2 - c2*b1) / det
    vy = (a1*c2 - a2*c1) / det
    if vx >= 0 and vy >= 0 and vx - vy >= 1 and 4*vx - vy >= 10 and vy <= 6:
        if (vx, vy) not in verts:
            verts.append((vx, vy))
print("Feasible vertices:", [(str(vx), str(vy), str(-2*vx + 3*vy)) for vx, vy in sorted(verts)])
assert max(-2*vx + 3*vy for vx, vy in verts) == 4
print("ALL CHECKS PASSED")
