"""Exact rational verification for IB/2010/P4/q20E (sugar production LP)."""
from fractions import Fraction
import itertools

# Maximise x + y + z
# subject to:
#   3x + 2y + 1z <= 44   (syrup A)
#   2x + 3y + 2z <= 51   (syrup B)
#   4x + 1y + 2z >= 12   (syrup C)  <=>  -4x - y - 2z <= -12
#   x, y, z >= 0

# Constraints in form a*x + b*y + c*z <= rhs
ineqs = [
    (Fraction(3), Fraction(2), Fraction(1), Fraction(44), "A"),
    (Fraction(2), Fraction(3), Fraction(2), Fraction(51), "B"),
    (Fraction(-4), Fraction(-1), Fraction(-2), Fraction(-12), "C"),
    (Fraction(-1), Fraction(0), Fraction(0), Fraction(0), "x>=0"),
    (Fraction(0), Fraction(-1), Fraction(0), Fraction(0), "y>=0"),
    (Fraction(0), Fraction(0), Fraction(-1), Fraction(0), "z>=0"),
]

def solve_3x3(rows):
    M = [list(r[:4]) for r in rows]
    for col in range(3):
        piv = None
        for r in range(col, 3):
            if M[r][col] != 0:
                piv = r
                break
        if piv is None:
            return None
        M[col], M[piv] = M[piv], M[col]
        pv = M[col][col]
        M[col] = [v / pv for v in M[col]]
        for r in range(3):
            if r != col and M[r][col] != 0:
                f = M[r][col]
                M[r] = [M[r][c] - f * M[col][c] for c in range(4)]
    return (M[0][3], M[1][3], M[2][3])

vertices = []
for comb in itertools.combinations(ineqs, 3):
    pt = solve_3x3(comb)
    if pt is None:
        continue
    x, y, z = pt
    if all(a*x + b*y + c*z <= rhs for a, b, c, rhs, _ in ineqs):
        if pt not in vertices:
            vertices.append(pt)

best_val = max(x + y + z for x, y, z in vertices)
opt_vertices = [pt for pt in vertices if sum(pt) == best_val]

print(f"Total feasible vertices: {len(vertices)}")
for pt in sorted(vertices):
    print(f"  vertex {tuple(str(v) for v in pt)} -> profit = {sum(pt)} ({float(sum(pt)):.4f})")
print(f"\nMaximum profit: {best_val} ({float(best_val)})")
print(f"Optimal vertices: {[tuple(str(v) for v in pt) for pt in opt_vertices]}")

# Verify full two-phase simplex tableaux
# Variables: x, y, z, s1, s2, s3 (surplus on C), a3 (artificial on C)
# Row 0: 3x + 2y + 1z + s1 = 44
# Row 1: 2x + 3y + 2z + s2 = 51
# Row 2: 4x + 1y + 2z - s3 + a3 = 12
def pivot(tab, r, c):
    pv = tab[r][c]
    tab[r] = [v / pv for v in tab[r]]
    for i in range(len(tab)):
        if i != r and tab[i][c] != 0:
            f = tab[i][c]
            tab[i] = [tab[i][j] - f * tab[r][j] for j in range(len(tab[0]))]

# Phase I: maximise -a3 = -12 + 4x + y + 2z - s3
# Store objective row as [coeff of var_j in P, ..., current P value] where P = val + sum(c_j * var_j)
# Actually standard row: obj - sum(c_j x_j) = val  => row stores [-c_j, ..., val], or directly store reduced costs c_j.
# Let's store constraint rows [a_ij, rhs] and objective row [c_j (to maximise), -current_val] so row_obj + factor*row_r keeps obj = const + sum c_j x_j:
# Specifically, if obj = V + sum c_j x_j, and constraint is sum a_rj x_j = b_r,
# then substituting x_c = b_r - sum_{j!=c} a_rj x_j gives V_new = V + c_c*b_r, c_j_new = c_j - c_c*a_rj.
# So storing [-c_j, V] in the objective row makes standard Gaussian elimination update BOTH!
vars_p1 = ["x", "y", "z", "s1", "s2", "s3", "a3"]
tab = [
    [Fraction(3), Fraction(2), Fraction(1), Fraction(1), Fraction(0), Fraction(0), Fraction(0), Fraction(44)],
    [Fraction(2), Fraction(3), Fraction(2), Fraction(0), Fraction(1), Fraction(0), Fraction(0), Fraction(51)],
    [Fraction(4), Fraction(1), Fraction(2), Fraction(0), Fraction(0), Fraction(-1), Fraction(1), Fraction(12)],
    [Fraction(-4), Fraction(-1), Fraction(-2), Fraction(0), Fraction(0), Fraction(1), Fraction(0), Fraction(-12)],
]
basis = ["s1", "s2", "a3"]

# Pivot 1: x enters (most negative entry -4 in obj row => +4 in P_I), a3 leaves (ratio 12/4=3)
pivot(tab, 2, 0)
basis[2] = "x"
print("\nAfter Phase I pivot (x enters, a3 leaves):")
print("  basis:", basis, "P_I =", tab[3][-1], "obj row:", [str(v) for v in tab[3]])
assert tab[3][-1] == 0

# Phase II: drop a3 (col 6), set objective P = x + y + z => row [-1, -1, -1, 0, 0, 0, 0]
# Adjust for basic x (row 2): add row 2 to obj row
tab2 = [row[:6] + [row[7]] for row in tab[:3]]
obj2 = [Fraction(-1), Fraction(-1), Fraction(-1), Fraction(0), Fraction(0), Fraction(0), Fraction(0)]
# eliminate basic x (col 0) using row 2
f = obj2[0]
obj2 = [obj2[j] - f * tab2[2][j] for j in range(7)]
tab2.append(obj2)
print("\nPhase II initial:")
print("  basis:", basis, "P =", tab2[3][-1], "obj row:", [str(v) for v in tab2[3]])

# Pivot: z enters (obj row col 2 is -1/2 => +1/2 in P)
# Ratios: row 0: (35)/( -1/2 )<0; row 1: (45)/(1)=45; row 2: (3)/(1/2)=6 => x leaves!
# Wait let's check ratios programmatically
for step in range(1, 5):
    neg = [j for j in range(6) if tab2[3][j] < 0]
    if not neg:
        break
    c = min(neg, key=lambda j: tab2[3][j])
    ratios = [(tab2[i][-1] / tab2[i][c], i) for i in range(3) if tab2[i][c] > 0]
    _, r = min(ratios)
    entering = vars_p1[c]
    leaving = basis[r]
    pivot(tab2, r, c)
    basis[r] = entering
    print(f"Phase II pivot {step}: {entering} enters, {leaving} leaves")
    print("  basis:", basis, "rhs:", [str(tab2[i][-1]) for i in range(3)], "P =", tab2[3][-1])
    print("  obj row:", [str(v) for v in tab2[3]])

assert tab2[3][-1] == Fraction(51, 2)
# Check alternate optimal pivot: s1 has 0 reduced cost at (37/4, 0, 65/4)
non_basic_zero = [vars_p1[j] for j in range(6) if vars_p1[j] not in basis and tab2[3][j] == 0]
print("Non-basic variables with zero reduced cost at optimum:", non_basic_zero)
assert non_basic_zero == ["s1"]

# Pivot s1 in to obtain the other optimal vertex (0, 0, 51/2)
c = vars_p1.index("s1")
ratios = [(tab2[i][-1] / tab2[i][c], i) for i in range(3) if tab2[i][c] > 0]
_, r = min(ratios)
leaving = basis[r]
pivot(tab2, r, c)
basis[r] = "s1"
print(f"Alternate optimal pivot: s1 enters, {leaving} leaves -> basis:", basis, "rhs:", [str(tab2[i][-1]) for i in range(3)], "P =", tab2[3][-1])
print("  obj row:", [str(v) for v in tab2[3]])
assert tab2[3][-1] == Fraction(51, 2)
sol_alt = {b: tab2[i][-1] for i, b in enumerate(basis)}
assert (sol_alt.get("x", 0), sol_alt.get("y", 0), sol_alt.get("z", 0)) == (0, 0, Fraction(51, 2))
print("ALL CHECKS PASSED")
