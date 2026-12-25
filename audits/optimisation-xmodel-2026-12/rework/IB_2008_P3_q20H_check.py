"""Exact rational verification for IB/2008/P3/q20H (simplex with |x3| <= 5)."""
from fractions import Fraction
import itertools

# Maximise x1 + 2x2 - 6x3
# subject to x1, x2 >= 0, -5 <= x3 <= 5, x1 + x2 + x3 <= 7, 2x2 + x3 >= 1.
# Substitute y3 = x3 + 5 (so x3 = y3 - 5, 0 <= y3 <= 10):
# Maximise 30 + x1 + 2x2 - 6y3
# subject to:
#   x1 + x2 + y3 <= 12
#       2x2 + y3 >= 6
#             y3 <= 10
#   x1, x2, y3 >= 0.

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

# Standard form with slacks s1, s3, surplus s2, artificial a2:
#  x1 +  x2 + y3 + s1                = 12
#       2x2 + y3      - s2      + a2 = 6
#             y3           + s3      = 10
# Phase I: maximise -a2 = -6 + 2x2 + y3 - s2
vars1 = ["x1", "x2", "y3", "s1", "s2", "s3", "a2"]
tab1 = [
    [Fraction(1), Fraction(1), Fraction(1), Fraction(1), Fraction(0), Fraction(0), Fraction(0), Fraction(12)],
    [Fraction(0), Fraction(2), Fraction(1), Fraction(0), Fraction(-1), Fraction(0), Fraction(1), Fraction(6)],
    [Fraction(0), Fraction(0), Fraction(1), Fraction(0), Fraction(0), Fraction(1), Fraction(0), Fraction(10)],
    [Fraction(0), Fraction(-2), Fraction(-1), Fraction(0), Fraction(1), Fraction(0), Fraction(0), Fraction(-6)],
]
basis = ["s1", "a2", "s3"]
show_tab("Phase I initial", tab1, basis, vars1)

# Pivot 1: x2 enters (col 1), a2 leaves (row 1, ratio 6/2=3 < 12/1)
pivot(tab1, 1, 1)
basis[1] = "x2"
show_tab("Phase I optimal (x2 enters, a2 leaves)", tab1, basis, vars1)
assert tab1[3][-1] == 0

# Phase II: maximise P = 30 + x1 + 2x2 - 6y3 => obj row [-1, -2, 6, 0, 0, 0, 30]
vars2 = ["x1", "x2", "y3", "s1", "s2", "s3"]
tab2 = [row[:6] + [row[7]] for row in tab1[:3]]
obj2 = [Fraction(-1), Fraction(-2), Fraction(6), Fraction(0), Fraction(0), Fraction(0), Fraction(30)]
# Eliminate basic x2 (row 1, col 1)
f = obj2[1]
obj2 = [obj2[j] - f * tab2[1][j] for j in range(7)]
tab2.append(obj2)
show_tab("Phase II initial", tab2, basis, vars2)

# Pivot 1: s2 enters (col 4, coeff -1) or x1 enters (col 0, coeff -1).
# Let's pivot s2 in (col 4): ratios: row 0: 9/(1/2)=18; row 1: neg; row 2: 0 => s1 leaves!
pivot(tab2, 0, 4)
basis[0] = "s2"
show_tab("Phase II optimal (s2 enters, s1 leaves)", tab2, basis, vars2)

assert all(tab2[3][j] >= 0 for j in range(6))
sol = {b: tab2[i][-1] for i, b in enumerate(basis)}
x1 = sol.get("x1", Fraction(0))
x2 = sol.get("x2", Fraction(0))
y3 = sol.get("y3", Fraction(0))
x3 = y3 - 5
opt_val = tab2[3][-1]
print(f"\nOptimal (x1, x2, x3) = ({x1}, {x2}, {x3}), max value = {opt_val}")
assert (x1, x2, x3) == (0, 12, -5) and opt_val == 54

# Independent vertex enumeration in original (x1, x2, x3) coordinates
ineqs = [
    (Fraction(1), Fraction(1), Fraction(1), Fraction(7)),    # x1 + x2 + x3 <= 7
    (Fraction(0), Fraction(-2), Fraction(-1), Fraction(-1)), # -2x2 - x3 <= -1
    (Fraction(0), Fraction(0), Fraction(1), Fraction(5)),    # x3 <= 5
    (Fraction(0), Fraction(0), Fraction(-1), Fraction(5)),   # -x3 <= 5
    (Fraction(-1), Fraction(0), Fraction(0), Fraction(0)),   # -x1 <= 0
    (Fraction(0), Fraction(-1), Fraction(0), Fraction(0)),   # -x2 <= 0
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

best = max(v[0] + 2*v[1] - 6*v[2] for v in verts)
best_pts = [v for v in verts if v[0] + 2*v[1] - 6*v[2] == best]
print(f"Vertex enumeration: {len(verts)} vertices, max = {best}, unique argmax = {best_pts}")
assert best == 54 and best_pts == [(0, 12, -5)]
print("ALL CHECKS PASSED")
