"""Blind audit check for IB/2010/P4/q20E (sugar LP). Claude Opus 5.5 fresh auditor."""
from fractions import Fraction as F
from itertools import combinations
import numpy as np
from scipy.optimize import linprog

# constraints as a.x <= b (C reversed), plus x,y,z >= 0
A = [[3, 2, 1], [2, 3, 2], [-4, -1, -2], [-1, 0, 0], [0, -1, 0], [0, 0, -1]]
b = [44, 51, -12, 0, 0, 0]
names = ["A", "B", "C", "x>=0", "y>=0", "z>=0"]

def solve3(rows):
    import sympy as sp
    M = sp.Matrix([A[r] for r in rows]); rhs = sp.Matrix([b[r] for r in rows])
    if M.det() == 0:
        return None
    return [F(int(sp.fraction(v)[0]), int(sp.fraction(v)[1])) for v in M.LUsolve(rhs)]

verts = []
for rows in combinations(range(6), 3):
    p = solve3(rows)
    if p is None:
        continue
    if all(sum(F(A[i][k]) * p[k] for k in range(3)) <= b[i] for i in range(6)):
        if p not in [v for v, _ in verts]:
            verts.append((p, sum(p)))
print("feasible vertices (x,y,z) and x+y+z:")
for p, s in sorted(verts, key=lambda t: -t[1]):
    print("  ", tuple(str(c) for c in p), str(s))
best = max(s for _, s in verts)
print("max value =", best)
print("optimal vertices:", [tuple(str(c) for c in p) for p, s in verts if s == best])

# dual certificate u = (0, 1/2, 0) for (A, B, -C rows)
u = [F(0), F(1, 2), F(0)]
col = [sum(u[i] * A[i][k] for i in range(3)) for k in range(3)]
print("dual u=(0,1/2,0): u^T A_rows =", [str(c) for c in col], ">= (1,1,1)?", all(c >= 1 for c in col),
      " dual objective =", str(sum(u[i] * b[i] for i in range(3))))

# scipy
r = linprog([-1, -1, -1], A_ub=A[:3], b_ub=b[:3], bounds=[(0, None)] * 3, method="highs")
print("scipy linprog: status", r.status, "x =", np.round(r.x, 6), "value =", -r.fun)

# optimal face: y=0, x+z=51/2, 0<=x<=37/4 -- check random points on it and that sum is 51/2
rng = np.random.default_rng(0)
for _ in range(5):
    x = F(int(rng.integers(0, 3701)), 400)
    p = [x, F(0), F(51, 2) - x]
    ok = all(sum(F(A[i][k]) * p[k] for k in range(3)) <= b[i] for i in range(6))
    print("  face point", [str(c) for c in p], "feasible", ok, "value", str(sum(p)))
# point just beyond x=37/4 infeasible
p = [F(37, 4) + F(1, 100), F(0), F(51, 2) - F(37, 4) - F(1, 100)]
print("x slightly > 37/4 feasible?", all(sum(F(A[i][k]) * p[k] for k in range(3)) <= b[i] for i in range(6)))
# integer optimum (if integrality were imposed)
best_int = max((x + y + z, (x, y, z)) for x in range(30) for y in range(30) for z in range(30)
               if 3*x+2*y+z <= 44 and 2*x+3*y+2*z <= 51 and 4*x+y+2*z >= 12)
print("integer optimum value", best_int[0])
