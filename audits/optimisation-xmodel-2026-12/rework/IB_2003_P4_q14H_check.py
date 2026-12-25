"""Exact rational verification for IB/2003/P4/q14H (two-phase simplex)."""
from fractions import Fraction
import itertools

# Minimise 5x1 - 12x2 + 13x3  <=>  Maximise P = -5x1 + 12x2 - 13x3
# s.t. 4x1 + 5x2       <= 9
#      6x1 + 4x2 +  x3 >= 12
#      3x1 + 2x2 -  x3 <= 3
#      x1, x2, x3 >= 0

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
# 4x1 + 5x2      + s1           = 9
# 6x1 + 4x2 + x3      - s2 + a2 = 12
# 3x1 + 2x2 - x3           + s3 = 3
# Phase I: maximise P_I = -a2 = -12 + 6x1 + 4x2 + x3 - s2
vars1 = ["x1", "x2", "x3", "s1", "s2", "s3", "a2"]
tab1 = [
    [Fraction(4), Fraction(5), Fraction(0), Fraction(1), Fraction(0), Fraction(0), Fraction(0), Fraction(9)],
    [Fraction(6), Fraction(4), Fraction(1), Fraction(0), Fraction(-1), Fraction(0), Fraction(1), Fraction(12)],
    [Fraction(3), Fraction(2), Fraction(-1), Fraction(0), Fraction(0), Fraction(1), Fraction(0), Fraction(3)],
    [Fraction(-6), Fraction(-4), Fraction(-1), Fraction(0), Fraction(1), Fraction(0), Fraction(0), Fraction(-12)],
]
basis = ["s1", "a2", "s3"]
show_tab("Phase I initial", tab1, basis, vars1)

# Pivot 1: x1 enters (col 0), s3 leaves (row 2, ratio 3/3=1 < 12/6=2 < 9/4=2.25)
pivot(tab1, 2, 0)
basis[2] = "x1"
show_tab("Phase I after pivot 1 (x1 enters, s3 leaves)", tab1, basis, vars1)

# Pivot 2: x3 enters (col 2, -3), a2 leaves (row 1, ratio 6/3=2 < 5/(4/3)=15/4)
pivot(tab1, 1, 2)
basis[1] = "x3"
show_tab("Phase I optimal (x3 enters, a2 leaves)", tab1, basis, vars1)
assert tab1[3][-1] == 0
assert all(tab1[3][j] >= 0 for j in range(7))

# Phase II: maximise P = -5x1 + 12x2 - 13x3 => initial obj row [5, -12, 13, 0, 0, 0, 0]
vars2 = ["x1", "x2", "x3", "s1", "s2", "s3"]
tab2 = [row[:6] + [row[7]] for row in tab1[:3]]
obj2 = [Fraction(5), Fraction(-12), Fraction(13), Fraction(0), Fraction(0), Fraction(0), Fraction(0)]
# Eliminate basic x3 (row 1, col 2) and basic x1 (row 2, col 0)
for r, col in [(1, 2), (2, 0)]:
    f = obj2[col]
    obj2 = [obj2[j] - f * tab2[r][j] for j in range(7)]
tab2.append(obj2)
show_tab("Phase II initial", tab2, basis, vars2)

# Pivot 1: x2 enters (col 1, -46/3), s1 leaves (row 0, ratio (7/3)/(7/3)=1 < (5/3)/(2/3)=5/2)
pivot(tab2, 0, 1)
basis[0] = "x2"
show_tab("Phase II optimal (x2 enters, s1 leaves)", tab2, basis, vars2)

assert all(tab2[3][j] >= 0 for j in range(6))
sol = {b: tab2[i][-1] for i, b in enumerate(basis)}
x1, x2, x3 = sol.get("x1", Fraction(0)), sol.get("x2", Fraction(0)), sol.get("x3", Fraction(0))
min_val = -tab2[3][-1]
print(f"\nSimplex optimal: (x1, x2, x3) = ({x1}, {x2}, {x3}), min value = {min_val}")
assert (x1, x2, x3) == (1, 1, 2) and min_val == 19

# Independent vertex enumeration (note feasible region is unbounded in +x3, where obj +13x3 increases)
ineqs = [
    (Fraction(4), Fraction(5), Fraction(0), Fraction(9)),
    (Fraction(-6), Fraction(-4), Fraction(-1), Fraction(-12)),
    (Fraction(3), Fraction(2), Fraction(-1), Fraction(3)),
    (Fraction(-1), Fraction(0), Fraction(0), Fraction(0)),
    (Fraction(0), Fraction(-1), Fraction(0), Fraction(0)),
    (Fraction(0), Fraction(0), Fraction(-1), Fraction(0)),
]

def solve_3x3(rows):
    M = [list(r) for r in rows]
    for col in range(3):
        piv = next((r for r in range(col, 3) if M[r][col] != 0), None)
        if piv is None:
            return None
        M[col], M[piv] = M[piv], M[col]
        pv = M[col][col]
        M[col] = [v / pv for v in M[col]]
        for r in range(3):
            if r != col and M[r][col] != 0:
                fac = M[r][col]
                M[r] = [M[r][c] - fac * M[col][c] for c in range(4)]
    return (M[0][3], M[1][3], M[2][3])

verts = []
for comb in itertools.combinations(ineqs, 3):
    pt = solve_3x3(comb)
    if pt is not None and all(a*pt[0] + b*pt[1] + c*pt[2] <= rhs for a, b, c, rhs in ineqs):
        if pt not in verts:
            verts.append(pt)

print("Feasible vertices:")
for v in sorted(verts):
    print(f"  {tuple(str(c) for c in v)} -> obj = {5*v[0] - 12*v[1] + 13*v[2]}")
best = min(5*v[0] - 12*v[1] + 13*v[2] for v in verts)
best_pts = [v for v in verts if 5*v[0] - 12*v[1] + 13*v[2] == best]
assert best == 19 and best_pts == [(1, 1, 2)]
print("ALL CHECKS PASSED")
