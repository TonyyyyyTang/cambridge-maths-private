"""Blind audit check for IB/2017/P1/q8H (Claude Opus 5.5 fresh auditor)."""
from fractions import Fraction as F
import numpy as np
from scipy.optimize import linprog
import sympy as sp

# exact simplex tableau: columns x1 x2 x3 z1 z2 | rhs ; last row = objective (reduced costs)
T = [[F(1),F(1),F(2),F(1),F(0),F(10)],
     [F(2),F(1),F(3),F(0),F(1),F(15)],
     [F(1),F(2),F(1),F(0),F(0),F(0)]]
def pivot(T, r, c):
    T = [row[:] for row in T]
    pv = T[r][c]; T[r] = [x/pv for x in T[r]]
    for i in range(len(T)):
        if i != r:
            f = T[i][c]; T[i] = [a - f*b for a, b in zip(T[i], T[r])]
    return T
def show(T):
    for row in T: print("   ", [str(x) for x in row])
print("initial tableau"); show(T)
T1 = pivot(T, 0, 1)
print("after x2 enters, z1 leaves"); show(T1)
assert all(x <= 0 for x in T1[2][:5])
print("optimal: x=(0,10,0), value =", -T1[2][5])

r = linprog([-1,-2,-1], A_ub=[[1,1,2],[2,1,3]], b_ub=[10,15], bounds=[(0,None)]*3)
print("scipy:", r.x, -r.fun)

# parametric: RHS (10-D, 15-D); basis {x2, z2}: B^{-1} b
D = sp.symbols('Delta')
B = sp.Matrix([[1,0],[1,1]])   # columns x2, z2
xb = B.inv()*sp.Matrix([10-D, 15-D])
print("basic values (x2, z2) =", list(xb), "; value =", sp.expand(2*xb[0]))
for d in [0, 2.5, 5, 7.5, 10]:
    r = linprog([-1,-2,-1], A_ub=[[1,1,2],[2,1,3]], b_ub=[10-d,15-d], bounds=[(0,None)]*3)
    print(f"Delta={d}: scipy value={-r.fun:.9f}, 20-2Delta={20-2*d}")
    # dual check: y=(2,0) feasible, objective equals primal
    rd = linprog([10-d,15-d], A_ub=-np.array([[1,2],[1,1],[2,3]]), b_ub=[-1,-2,-1], bounds=[(0,None)]*2)
    print(f"           dual value={rd.fun:.9f}, y={rd.x}")
